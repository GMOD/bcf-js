import { expect, test } from 'vitest'

import {
  CHAR,
  numberToText,
  readText,
  shortestFloat,
  textToNumber,
  vectorToText,
} from '../src/typedValue.ts'

// bcftools prints six significant digits, so it writes 1.23457e+06 here
test('a float keeps every digit the file holds, and no more', () => {
  for (const value of [
    0.1, 1e-10, 0.00469925, 9938.2, 1234567, 16777216, 12300000000, 1.5e30,
  ]) {
    expect(shortestFloat(Math.fround(value))).toBe(value)
  }
  // nine digits, the most any float32 needs
  expect(Math.fround(shortestFloat(Math.fround(1 / 3)))).toBe(
    Math.fround(1 / 3),
  )
})

test('numbers are spelled as htslib spells them', () => {
  expect(
    [undefined, Number.NaN, Infinity, -Infinity, -0, 1.5].map(numberToText),
  ).toEqual(['.', 'nan', 'inf', '-inf', '-0', '1.5'])
})

test('text reads back as the number it spells', () => {
  for (const value of [Infinity, -Infinity, Number.NaN, -0, 1.5, 1e-10]) {
    expect(textToNumber(numberToText(value))).toBe(value)
  }
  expect(textToNumber('+INFINITY')).toBe(Infinity)
})

test('text ends at its padding, short or long, ASCII or not', () => {
  const encode = (s: string) => new TextEncoder().encode(s)
  for (const text of ['', 'abc', 'café', 'x'.repeat(100), 'é'.repeat(50)]) {
    const bytes = encode(`${text}\0\0`)
    expect(readText(bytes, 0, bytes.length)).toBe(text)
    expect(readText(encode(text), 0, encode(text).length)).toBe(text)
  }
})

test("htslib's one-byte missing string reads as `.`", () => {
  const bytes = Uint8Array.of(7, 120, 0)
  const block = { bytes, view: new DataView(bytes.buffer) }
  const text = (start: number) =>
    vectorToText(block, { type: CHAR, length: 1, start, end: start + 1 }, start)
  expect([0, 1, 2].map(text)).toEqual(['.', 'x', '.'])
})
