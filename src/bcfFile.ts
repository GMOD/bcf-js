import { CSI } from '@gmod/bam'
import { unzip, unzipChunkSegments } from '@gmod/bgzf-filehandle'
import { SharedReadCache } from '@gmod/shared-read-cache'
import { LocalFile, RemoteFile } from 'generic-filehandle2'

import { parseHeader } from './header.ts'
import { readRecords } from './readRecords.ts'

import type { BcfHeader } from './header.ts'
import type { BcfRecord } from './record.ts'
import type { Chunk } from '@gmod/bam'
import type { BgzfWorkerPool } from '@gmod/bgzf-filehandle'
import type { Budget } from '@gmod/shared-read-cache'
import type { GenericFilehandle } from 'generic-filehandle2'

const MAX_BGZF_BLOCK = 1 << 16
const MAX_READ_AHEAD_CHUNKS = 6
const DEFAULT_CHUNK_CACHE_BYTES = 1024 * 1024 * 1024
const DEFAULT_CHUNK_CACHE_IDLE_TIMEOUT_MS = 3 * 60 * 1000

export interface BcfOpts {
  signal?: AbortSignal
  /** Called as chunks arrive, with compressed bytes so far and in total. */
  onProgress?: (bytesDownloaded: number, totalBytes?: number) => void
}

export interface BcfFileOptions {
  filehandle?: GenericFilehandle
  path?: string
  url?: string
  /** The index; `path` or `url` with `.csi` appended when left out. */
  csiFilehandle?: GenericFilehandle
  csiPath?: string
  csiUrl?: string
  /**
   * Budget for decompressed chunks kept between queries, in bytes. Default 1GB.
   * Size it to hold several queries: below one query's worth, every chunk is
   * evicted before it is read again.
   */
  chunkCacheSize?: number
  /**
   * Drop a chunk nothing has read for this many milliseconds. Default 3
   * minutes; 0 keeps chunks until `chunkCacheSize` evicts them.
   */
  chunkCacheIdleTimeoutMs?: number
  /** A budget shared with other files, also in decompressed bytes. */
  chunkCacheBudget?: Budget
  /**
   * A `@gmod/bgzf-filehandle` worker pool to inflate chunks on, or the promise
   * `getSharedWorkerPool()` returns. Undefined inflates on the calling thread.
   */
  bgzfWorkerPool?:
    BgzfWorkerPool | Promise<BgzfWorkerPool | undefined> | undefined
}

// What a built record weighs on the heap beside the bytes it is a view into,
// measured on 400,000 sites-only records. Those take ~55 bytes each, so a
// budget counting bytes alone would hold eight times what it was given.
const RECORD_HEAP_BYTES = 400

interface CachedChunk {
  records: BcfRecord[]
  bytes: number
}

function resolveFilehandle(
  filehandle?: GenericFilehandle,
  path?: string,
  url?: string,
) {
  return (
    filehandle ??
    (path ? new LocalFile(path) : url ? new RemoteFile(url) : undefined)
  )
}

/** A bgzipped BCF with a CSI index, as `bcftools index` writes. */
export default class BcfFile {
  private readonly filehandle: GenericFilehandle
  private readonly index: CSI
  private readonly bgzfWorkerPool: BcfFileOptions['bgzfWorkerPool']
  private readonly headerCache = new SharedReadCache<string, BcfHeader>({})
  private readonly chunkCache: SharedReadCache<Chunk, CachedChunk>

  constructor({
    filehandle,
    path,
    url,
    csiFilehandle,
    csiPath,
    csiUrl,
    chunkCacheSize = DEFAULT_CHUNK_CACHE_BYTES,
    chunkCacheIdleTimeoutMs = DEFAULT_CHUNK_CACHE_IDLE_TIMEOUT_MS,
    chunkCacheBudget,
    bgzfWorkerPool,
  }: BcfFileOptions) {
    const bcf = resolveFilehandle(filehandle, path, url)
    if (!bcf) {
      throw new TypeError('no BCF given: pass filehandle, path or url')
    }
    const csi =
      resolveFilehandle(csiFilehandle, csiPath, csiUrl) ??
      resolveFilehandle(undefined, path && `${path}.csi`, url && `${url}.csi`)
    if (!csi) {
      throw new TypeError(
        'no index given: pass csiFilehandle, csiPath or csiUrl',
      )
    }
    this.filehandle = bcf
    this.index = new CSI({ filehandle: csi })
    this.bgzfWorkerPool = bgzfWorkerPool
    this.chunkCache = new SharedReadCache<Chunk, CachedChunk>({
      maxSize: chunkCacheSize,
      idleTimeoutMs: chunkCacheIdleTimeoutMs,
      ...(chunkCacheBudget ? { budget: chunkCacheBudget } : {}),
      sizeOf: chunk => chunk.bytes,
      cacheKey: ({ minv, maxv }) => `${minv.toString()}-${maxv.toString()}`,
      fill: (chunk, signal) => this.readChunk(chunk, signal),
    })
  }

  /** Drop every cached chunk. */
  clearChunkCache() {
    this.chunkCache.clear()
  }

  /** The parsed header, read once and shared by every caller. */
  getHeader(opts: BcfOpts = {}) {
    // read under the cache's own signal, so one caller's abort leaves the
    // others their header
    return this.headerCache.get('header', opts.signal, signal =>
      this.readHeader({ ...opts, signal }),
    )
  }

  private async readHeader(opts: BcfOpts) {
    // one block holds most headers, so ask for it beside the index
    const [{ firstDataLine }, first] = await Promise.all([
      this.index.parse(opts),
      this.readHeaderBytes(MAX_BGZF_BLOCK, opts),
    ])
    let { header, atEnd } = first
    // the records start where the header ends, so the index sizes the rest
    let length = Math.max(
      (firstDataLine?.blockPosition ?? 0) + MAX_BGZF_BLOCK,
      2 * MAX_BGZF_BLOCK,
    )
    while (!header && !atEnd) {
      ;({ header, atEnd } = await this.readHeaderBytes(length, opts))
      length *= 2
    }
    if (!header) {
      throw new Error('malformed BCF: the file ends inside its header')
    }
    return header
  }

  private async readHeaderBytes(length: number, { signal }: BcfOpts) {
    const bytes = await this.filehandle.read(length, 0, { signal })
    return {
      header: parseHeader(await unzip(bytes)),
      atEnd: bytes.length < length,
    }
  }

  /** Names of the contigs that have records, in header order. */
  async getReferenceSequenceNames(opts: BcfOpts = {}) {
    const [header, index] = await Promise.all([
      this.getHeader(opts),
      this.index.parse(opts),
    ])
    return header.contigs.filter((_name, refId) => {
      const bins = index.indices(refId)?.binIndex
      return bins !== undefined && Object.keys(bins).length > 0
    })
  }

  /** Number of records on a contig, from the index. */
  async lineCount(refName: string, opts: BcfOpts = {}) {
    const refId = (await this.getHeader(opts)).refId(refName)
    return refId === -1 ? 0 : this.index.lineCount(refId, opts)
  }

  /** Compressed bytes the regions take to read, from the index alone. */
  async bytesForRegions(
    regions: { refName: string; start: number; end: number }[],
    opts: BcfOpts = {},
  ) {
    const header = await this.getHeader(opts)
    return this.index.estimatedBytesForRegions(
      regions
        .map(({ refName, start, end }) => ({
          refId: header.refId(refName),
          start,
          end,
        }))
        .filter(({ refId }) => refId !== -1),
      opts,
    )
  }

  /**
   * The records overlapping `[start, end)`, 0-based, in file order. A name the
   * header lacks yields none.
   */
  async getRecords(
    refName: string,
    start: number,
    end: number,
    opts: BcfOpts = {},
  ) {
    const { signal, onProgress } = opts
    if (start > end) {
      throw new TypeError('start must be less than or equal to end')
    }
    const refId = (await this.getHeader(opts)).refId(refName)
    const found: BcfRecord[] = []
    if (refId === -1 || start === end) {
      return found
    }
    const chunks = await this.index.blocksForRange(refId, start, end, opts)

    let totalBytes = 0
    for (const chunk of chunks) {
      totalBytes += chunk.fetchedSize()
    }
    let downloadedBytes = 0
    onProgress?.(0, totalBytes)

    // SYNC: ~/src/gmod/tabix-js/src/tabixIndexedFile.ts getLines. The index
    // offers chunks the early return can leave unread, so reading ahead starts
    // at one chunk and doubles with each that turned out to be needed.
    const reads: Promise<CachedChunk>[] = []
    const startReads = (count: number) => {
      while (reads.length < Math.min(count, chunks.length)) {
        const read = this.chunkCache.get(chunks[reads.length]!, signal)
        // a read the early return skips is never awaited
        read.catch(() => undefined)
        reads.push(read)
      }
    }
    let readAhead = 1
    startReads(1)
    let reachedContig = false
    for (const [i, chunk] of chunks.entries()) {
      const { records } = await reads[i]!
      downloadedBytes += chunk.fetchedSize()
      onProgress?.(downloadedBytes, totalBytes)
      for (const record of records) {
        if (record.refId === refId) {
          reachedContig = true
          if (record.start >= end) {
            return found
          }
          if (record.end > start) {
            found.push(record)
          }
        } else if (reachedContig) {
          // a contig's records are contiguous, but contigs need not come in
          // header order, so a larger refId alone says nothing
          return found
        }
      }
      readAhead = Math.min(readAhead * 2, MAX_READ_AHEAD_CHUNKS)
      startReads(i + 1 + readAhead)
    }
    return found
  }

  private async readChunk(chunk: Chunk, signal: AbortSignal) {
    const [header, bytes] = await Promise.all([
      this.getHeader({ signal }),
      this.filehandle.read(chunk.fetchedSize(), chunk.minv.blockPosition, {
        signal,
      }),
    ])
    // a local read runs to completion whatever the signal says, so stop here
    // before inflating bytes nobody is waiting for
    signal.throwIfAborted()
    const inflated = await unzipChunkSegments(
      bytes,
      chunk,
      await this.bgzfWorkerPool,
    )
    const records = readRecords(inflated, chunk.minv.dataPosition, header)
    return {
      records,
      bytes: inflated.segments.reduce(
        (sum, s) => sum + s.length,
        records.length * RECORD_HEAP_BYTES,
      ),
    }
  }
}
