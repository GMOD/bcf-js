import { readFileSync } from 'node:fs'

import { LocalFile } from 'generic-filehandle2'
import { expect, test, vi } from 'vitest'

import { BcfFile } from '../src/index.ts'
import { allRecords, dataPath, openFixture } from './fixtures.ts'

test.each(['1kg_gt', '1kg_formats', 'sv_sites', 'edge42', 'reversed'])(
  '%s: a range query returns the records overlapping it',
  async name => {
    const { bcf } = openFixture(name)
    const all = await allRecords(bcf)
    const edges = all.flatMap(r => [r.start, r.start + 1, r.end])
    const step = Math.max(1, Math.floor(edges.length / 40))
    for (let i = 0; i < edges.length; i += step) {
      for (const width of [1, 100, 5000]) {
        const start = Math.max(0, edges[i]!)
        const end = start + width
        const { CHROM } = all[Math.floor(i / 3)]!
        const found = await bcf.getRecords(CHROM, start, end)
        expect(found.map(r => r.fileOffset)).toEqual(
          all
            .filter(r => r.CHROM === CHROM && r.start < end && r.end > start)
            .map(r => r.fileOffset),
        )
      }
    }
  },
)

test('contigs stored out of header order are each found', async () => {
  const { bcf } = openFixture('reversed')
  expect(await bcf.getReferenceSequenceNames()).toEqual(['chrA', 'chrB'])
  expect(await bcf.lineCount('chrA')).toBe(1)
  expect(await bcf.lineCount('chrB')).toBe(6)
  expect(await bcf.getRecords('chrA', 0, 1000)).toHaveLength(1)
  expect(await bcf.getRecords('chrB', 0, 1000)).toHaveLength(6)
})

test('a contig with no records, or not in the header, yields none', async () => {
  const { bcf } = openFixture('reversed')
  expect(await bcf.getRecords('chrEmpty', 0, 1000)).toEqual([])
  expect(await bcf.getRecords('nope', 0, 1000)).toEqual([])
  expect(await bcf.lineCount('nope')).toBe(0)
  expect(await bcf.getRecords('chrB', 5, 5)).toEqual([])
  await expect(bcf.getRecords('chrB', 6, 5)).rejects.toThrow(TypeError)
})

test('bytesForRegions reads the index alone', async () => {
  const filehandle = new LocalFile(dataPath('1kg_formats.bcf'))
  const read = vi.spyOn(filehandle, 'read')
  const { bcf } = openFixture('1kg_formats', {
    filehandle,
    csiPath: dataPath('1kg_formats.bcf.csi'),
  })
  await bcf.getHeader()
  const before = read.mock.calls.length
  expect(
    await bcf.bytesForRegions([{ refName: 'chr1', start: 0, end: 1e6 }]),
  ).toBeGreaterThan(100_000)
  expect(read).toHaveBeenCalledTimes(before)
})

test('a repeat query reads nothing and never stats the file', async () => {
  const filehandle = new LocalFile(dataPath('1kg_gt.bcf'))
  const read = vi.spyOn(filehandle, 'read')
  const stat = vi.spyOn(filehandle, 'stat')
  const { bcf } = openFixture('1kg_gt', {
    filehandle,
    csiPath: dataPath('1kg_gt.bcf.csi'),
  })
  const first = await bcf.getRecords('22', 0, 1e8)
  const before = read.mock.calls.length
  expect(await bcf.getRecords('22', 0, 1e8)).toEqual(first)
  expect(read).toHaveBeenCalledTimes(before)
  expect(stat).not.toHaveBeenCalled()
  bcf.clearChunkCache()
  await bcf.getRecords('22', 0, 1e8)
  expect(read.mock.calls.length).toBeGreaterThan(before)
})

test("one caller's abort leaves another's query alone", async () => {
  const { bcf } = openFixture('1kg_gt')
  const aborter = new AbortController()
  const aborted = bcf.getRecords('22', 0, 1e8, { signal: aborter.signal })
  const other = bcf.getRecords('22', 0, 1e8)
  aborter.abort()
  await expect(aborted).rejects.toThrow(/abort/i)
  expect((await other).length).toBe(80)
})

test('progress ends at the total', async () => {
  const { bcf } = openFixture('1kg_formats')
  const onProgress = vi.fn()
  await bcf.getRecords('chr1', 0, 1e6, { onProgress })
  const [done, total] = onProgress.mock.lastCall as [number, number]
  expect(done).toBe(total)
})

test('a file that is not BCF says so', async () => {
  const bcf = new BcfFile({
    path: dataPath('edge42.vcf.gz'),
    csiPath: dataPath('edge42.bcf.csi'),
  })
  await expect(bcf.getHeader()).rejects.toThrow('not a BCF file')
})

test('a BCF cut off inside its header says so', async () => {
  const bytes = readFileSync(dataPath('edge42.bcf'))
  const filehandle = new LocalFile('unused')
  // the empty BGZF block that ends every file, and nothing else
  vi.spyOn(filehandle, 'read').mockResolvedValue(
    new Uint8Array(bytes.subarray(-28)),
  )
  const bcf = new BcfFile({ filehandle, csiPath: dataPath('edge42.bcf.csi') })
  await expect(bcf.getHeader()).rejects.toThrow('ends inside its header')
})

test('a missing source or index is refused up front', () => {
  expect(() => new BcfFile({})).toThrow('no BCF given')
  expect(
    () => new BcfFile({ filehandle: new LocalFile(dataPath('edge42.bcf')) }),
  ).toThrow('no index given')
})
