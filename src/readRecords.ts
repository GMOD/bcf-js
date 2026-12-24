import { BcfRecord } from './record.ts'

import type { BcfHeader } from './header.ts'
import type { ChunkSegments } from '@gmod/bgzf-filehandle'

const LENGTHS_BYTES = 8
const FIXED_BYTES = 24

function concat(a: Uint8Array, b: Uint8Array) {
  const joined = new Uint8Array(a.length + b.length)
  joined.set(a)
  joined.set(b, a.length)
  return joined
}

function viewOf(bytes: Uint8Array) {
  return new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength)
}

/** Size of the record at `offset`, or Infinity if its lengths are cut off. */
function recordSize(bytes: Uint8Array, view: DataView, offset: number) {
  if (offset + LENGTHS_BYTES > bytes.length) {
    return Infinity
  }
  const shared = view.getUint32(offset, true)
  if (shared < FIXED_BYTES) {
    throw new Error(`malformed BCF: a record of ${shared} bytes`)
  }
  return LENGTHS_BYTES + shared + view.getUint32(offset + 4, true)
}

/**
 * The records of a decompressed chunk, which starts at `dataPosition` within
 * its first block. A record can straddle two segments; one cut off by the end
 * of the chunk belongs to the next chunk and is left out.
 */
export function readRecords(
  { segments, cpositions, dpositions }: ChunkSegments,
  dataPosition: number,
  header: BcfHeader,
) {
  const records: BcfRecord[] = []
  let blockIdx = 0

  // `joined` counts from the start of the chunk
  const emit = (
    bytes: Uint8Array,
    view: DataView,
    at: number,
    joined: number,
  ) => {
    // positions count from the start of the chunk's first block
    const position = joined + dataPosition
    while (
      blockIdx + 1 < dpositions.length &&
      position >= dpositions[blockIdx + 1]!
    ) {
      blockIdx++
    }
    // dpositions[0] is where the chunk starts, not where its block does
    const blockStart = blockIdx === 0 ? 0 : dpositions[blockIdx]!
    const fileOffset = cpositions[blockIdx]! * 0x10000 + (position - blockStart)
    records.push(new BcfRecord(header, { bytes, view }, at, fileOffset))
  }

  let base = 0
  let carry = new Uint8Array(0)
  for (const segment of segments) {
    let offset = 0
    if (carry.length > 0) {
      // enough of the segment to read the lengths, then the record
      const lengths = concat(carry, segment.subarray(0, LENGTHS_BYTES))
      const size = recordSize(lengths, viewOf(lengths), 0)
      const need = size - carry.length
      if (need > segment.length) {
        carry = concat(carry, segment)
        base += segment.length
        continue
      }
      const bytes = concat(carry, segment.subarray(0, need))
      emit(bytes, viewOf(bytes), 0, base - carry.length)
      offset = need
    }
    const view = viewOf(segment)
    let size = recordSize(segment, view, offset)
    while (offset + size <= segment.length) {
      emit(segment, view, offset, base + offset)
      offset += size
      size = recordSize(segment, view, offset)
    }
    carry = segment.slice(offset)
    base += segment.length
  }
  return records
}
