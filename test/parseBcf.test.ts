import { readFileSync } from 'node:fs'
import { gunzipSync } from 'node:zlib'

import { expect, test } from 'vitest'

import { bcfToVcf, isBcf, parseBcf } from '../src/index.ts'
import { allRecords, dataPath, openFixture, sixDigits } from './fixtures.ts'

function decompressed(name: string) {
  return new Uint8Array(gunzipSync(readFileSync(dataPath(name))))
}

test.each(['edge42', 'edge44', 'reversed', 'wide', '1kg_gt', 'sv_sites'])(
  '%s: a whole file reads as its index reads it, and as bcftools prints it',
  async name => {
    const { bcf, headerText, vcfLines } = openFixture(name)
    const bytes = decompressed(`${name}.bcf`)
    const { header, records } = parseBcf(bytes)
    const text = records.map(r => r.toString())
    expect(text).toEqual((await allRecords(bcf)).map(r => r.toString()))
    expect(text.map(sixDigits)).toEqual(vcfLines.map(sixDigits))
    expect(new Set(records.map(r => r.fileOffset)).size).toBe(records.length)
    expect(header.text).toBe(headerText)
    expect(bcfToVcf(bytes)).toBe(`${headerText}${text.join('\n')}\n`)
  },
)

test('isBcf tells a BCF from VCF text and from nothing', () => {
  expect(isBcf(decompressed('edge42.bcf'))).toBe(true)
  expect(isBcf(decompressed('edge42.vcf.gz'))).toBe(false)
  expect(isBcf(new Uint8Array(0))).toBe(false)
})

test('a file with no records is its header', () => {
  const bytes = decompressed('edge42.bcf')
  const { header, records } = parseBcf(bytes)
  const empty = bytes.subarray(0, records[0]!.fileOffset)
  expect(parseBcf(empty).records).toEqual([])
  expect(bcfToVcf(empty)).toBe(header.text)
})

test('a file cut off anywhere says so', () => {
  const bytes = decompressed('edge42.bcf')
  const { records } = parseBcf(bytes)
  const start = records[0]!.fileOffset
  expect(() => parseBcf(bytes.subarray(0, 5))).toThrow('inside its header')
  expect(() => parseBcf(bytes.subarray(0, start - 1))).toThrow(
    'inside its header',
  )
  for (const cut of [start + 3, start + 20, bytes.length - 1]) {
    expect(() => parseBcf(bytes.subarray(0, cut))).toThrow('inside a record')
  }
})
