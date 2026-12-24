import { isDeepStrictEqual } from 'node:util'

import { expect, test } from 'vitest'

import { allRecords, openFixture, sixDigits } from './fixtures.ts'

import type { FormatFieldsCallback, Variant } from '@gmod/vcf'

const FIXTURES = [
  'edge42',
  'edge44',
  'reversed',
  'wide',
  '1kg_gt',
  '1kg_formats',
  'sv_sites',
  'odd',
  'reheadered',
]

// numbers as bcftools prints them, so its VCF and the BCF compare equal
function rounded(value: unknown): unknown {
  return typeof value === 'number' && Number.isFinite(value)
    ? +value.toPrecision(Number.isInteger(value) ? 10 : 6)
    : Array.isArray(value)
      ? value.map(rounded)
      : typeof value === 'object' && value !== null
        ? Object.fromEntries(
            Object.entries(value).map(([k, v]) => [k, rounded(v)]),
          )
        : value
}

// `toEqual` is slow enough over thousands of samples to time out on a busy
// machine, so it runs only to describe a difference
function expectSame(actual: unknown, expected: unknown) {
  if (!isDeepStrictEqual(actual, expected)) {
    expect(actual).toEqual(expected)
  }
}

function readFields(
  record: {
    processFormatFields: (keys: string[], cb: FormatFieldsCallback) => void
  },
  keys: string[],
) {
  const seen: (string | undefined)[][] = []
  record.processFormatFields(keys, (str, ranges, sampleIdx) => {
    seen[sampleIdx] = keys.map((_key, k) =>
      ranges[k * 2] === -1
        ? undefined
        : sixDigits(str.slice(ranges[k * 2], ranges[k * 2 + 1])),
    )
  })
  return seen
}

function readGenotypes(record: Pick<Variant, 'processGenotypes'>) {
  const seen: string[] = []
  record.processGenotypes((str, start, end, sampleIdx) => {
    seen[sampleIdx] = str.slice(start, end)
  })
  return seen
}

// bcftools moves the PASS line when it prints a reheadered file
test.each(FIXTURES.filter(name => name !== 'reheadered'))(
  '%s: the header is the one bcftools prints',
  async name => {
    const { bcf, headerText } = openFixture(name)
    expect((await bcf.getHeader()).text).toBe(headerText)
  },
)

test.each(FIXTURES)('%s: records print as bcftools prints them', async name => {
  const { bcf, vcfLines } = openFixture(name)
  const records = await allRecords(bcf)
  expect(records.map(r => sixDigits(r.toString()))).toEqual(
    vcfLines.map(sixDigits),
  )
})

// decodes every sample of the large fixtures twice over, which passes the
// default five seconds when the machine is loaded
const TIMEOUT = 60_000

test.each(FIXTURES)(
  '%s: records answer as Variant does',
  { timeout: TIMEOUT },
  async name => {
    const { bcf, variants } = openFixture(name)
    const records = await allRecords(bcf)
    expect(records).toHaveLength(variants.length)
    for (const [i, record] of records.entries()) {
      const variant = variants[i]!
      expectSame(rounded(record.toJSON()), rounded(variant.toJSON()))
      expectSame(record.GENOTYPES(), variant.GENOTYPES())
      expectSame(rounded(record.SAMPLES()), rounded(variant.SAMPLES()))
      expectSame(record.sampleNames, variant.sampleNames)
      expectSame(readGenotypes(record), readGenotypes(variant))

      // `.` stands for a record with no FORMAT fields, and is no field's name
      const fields = variant.FORMAT?.split(':').filter(key => key !== '.')
      const keys = [...(fields ?? []), 'absent']
      expectSame(readFields(record, keys), readFields(variant, keys))

      for (const key of [...Object.keys(variant.INFO), 'absent']) {
        expectSame(rounded(record.infoValue(key)), rounded(variant.INFO[key]))
      }
    }
  },
)

test('genotypeCodes names each distinct genotype once', async () => {
  const { bcf, variants } = openFixture('1kg_formats')
  for (const [i, record] of (await allRecords(bcf)).entries()) {
    const { codes, genotypes } = record.genotypeCodes()!
    expect(new Set(genotypes).size).toBe(genotypes.length)
    expect(Array.from(codes, code => genotypes[code])).toEqual(
      readGenotypes(variants[i]!),
    )
  }
})

test('formatNumbers reads a field past every width of integer', async () => {
  const { bcf } = openFixture('edge42')
  const record = (await allRecords(bcf))[1]!
  expect(record.formatNumbers('GQ')).toEqual({
    valuesPerSample: 1,
    values: Float64Array.of(48, Number.NaN, 300),
  })
  expect(record.formatNumbers('AD')).toEqual({
    valuesPerSample: 3,
    values: Float64Array.of(1, 2, 3, NaN, NaN, NaN, 70000, 2, NaN),
  })
  expect(record.formatNumbers('FT')).toBeUndefined()
  expect(record.formatNumbers('PL')).toBeUndefined()
})

test('a float reads as the decimal it was written as', async () => {
  const { bcf } = openFixture('edge42')
  const record = (await allRecords(bcf))[1]!
  expect(record.QUAL).toBe(29.5)
  expect([...record.formatNumbers('VAF')!.values]).toContain(0.12345679)
  expect(record.INFO.AF).toEqual([0.5, 1e-10])
})

test('quoted header text is not read as keys', async () => {
  const { bcf } = openFixture('wide')
  const { strings } = await bcf.getHeader()
  expect(strings).toEqual(['PASS', 'NOTE', 'GT', 'PS'])
})
