import { readFileSync } from 'node:fs'

import { unzip } from '@gmod/bgzf-filehandle'
import { LocalFile } from 'generic-filehandle2'
import { expect, test } from 'vitest'

import { parseHeader } from '../src/header.ts'
import { BcfFile } from '../src/index.ts'
import { readRecords } from '../src/readRecords.ts'
import { allRecords, dataPath, openFixture } from './fixtures.ts'

// Records bcftools reads and does not write, made by changing bytes in one it
// did. `change` gets the record's bytes, from its two length words on.
async function changed(
  name: string,
  recordIdx: number,
  change: (record: Uint8Array) => void,
) {
  const bytes = Uint8Array.from(await unzip(readFileSync(dataPath(name))))
  const view = new DataView(bytes.buffer)
  const start = 9 + view.getUint32(5, true)
  const sizeAt = (at: number) =>
    8 + view.getUint32(at, true) + view.getUint32(at + 4, true)
  let at = start
  for (let i = 0; i < recordIdx; i++) {
    at += sizeAt(at)
  }
  change(bytes.subarray(at, at + sizeAt(at)))
  const zeros = Float64Array.of(0)
  return readRecords(
    {
      segments: [bytes.subarray(start)],
      cpositions: zeros,
      dpositions: zeros,
    },
    0,
    parseHeader(bytes)!,
  )
}

test('a genotype left off and one written `.` share a code', async () => {
  const [record] = await allRecords(openFixture('odd').bcf)
  expect(record!.genotypeCodes()).toEqual({
    codes: Uint32Array.of(0, 0, 1, 2),
    genotypes: ['.', '0|1', '1'],
  })
})

test('a phase bit that means nothing before VCF 4.4 splits no genotype', async () => {
  const records = await changed('odd.bcf', 1, record => {
    // the first allele of the second sample, GT being the last field
    record[record.length - 6]! |= 1
  })
  expect(records[1]!.genotypeCodes()).toEqual({
    codes: Uint32Array.of(0, 0, 1, 2),
    genotypes: ['0|1', '0/1', '1|0'],
  })
})

test('infoValue takes the last of a repeated key, as INFO does', async () => {
  const record = (await allRecords(openFixture('odd').bcf))[1]!
  expect(record.INFO.DP).toEqual([2])
  expect(record.infoValue('DP')).toEqual([2])
})

test('INFO follows the header where reheadering changed a type', async () => {
  const [record] = await allRecords(openFixture('reheadered').bcf)
  expect(record!.INFO).toEqual({ S: [5, 0.5, Infinity], DP: ['7'] })
})

test('a negative reference length falls back to REF', async () => {
  const [record] = await changed('odd.bcf', 0, bytes => {
    new DataView(bytes.buffer, bytes.byteOffset).setInt32(16, -5, true)
  })
  expect([record!.start, record!.end]).toEqual([9, 19])
})

test('a field count with no samples behind it is ignored', async () => {
  for (const idx of [0, 115]) {
    const records = await changed('sv_sites.bcf', idx, record => {
      record[8 + 23] = 1
    })
    expect(records).toHaveLength(116)
    expect(records[idx]!.genotypeCodes()).toBeUndefined()
    expect(records[idx]!.GENOTYPES()).toEqual({})
    expect(records[idx]!.FORMAT).toBeUndefined()
  }
})

test('a budget counts the records built, not only their bytes', async () => {
  const read = async (chunkCacheSize: number) => {
    const filehandle = new LocalFile(dataPath('sv_sites.bcf'))
    const bcf = new BcfFile({
      filehandle,
      csiPath: dataPath('sv_sites.bcf.csi'),
      chunkCacheSize,
    })
    await bcf.getRecords('chr1', 0, 1e9)
    return (bcf as unknown as { chunkCache: { totalSize: number } }).chunkCache
      .totalSize
  }
  const records = await allRecords(openFixture('sv_sites').bcf)
  const bytes = records.reduce((sum, r) => sum + r.byteLength, 0)
  expect(await read(1e9)).toBeGreaterThanOrEqual(bytes + 116 * 400)
})
