import { headerEnd, parseHeader } from './header.ts'
import { readRecords } from './readRecords.ts'
import { readText } from './typedValue.ts'

/** Whether decompressed bytes are a BCF, by the magic that opens one. */
export function isBcf(bytes: Uint8Array) {
  return bytes.length >= 3 && readText(bytes, 0, 3) === 'BCF'
}

/**
 * The header and every record of a whole BCF, which needs no index. `bytes`
 * are the file's decompressed contents, and each record's `fileOffset` is its
 * offset into them.
 */
export function parseBcf(bytes: Uint8Array) {
  const header = parseHeader(bytes)
  if (!header) {
    throw new Error('malformed BCF: the file ends inside its header')
  }
  const start = headerEnd(bytes)
  const zero = Float64Array.of(0)
  const records = readRecords(
    {
      segments: [bytes.subarray(start)],
      cpositions: zero,
      dpositions: zero,
    },
    start,
    header,
  )
  const last = records.at(-1)
  const end = last ? last.fileOffset + last.byteLength : start
  if (end !== bytes.length) {
    throw new Error('malformed BCF: the file ends inside a record')
  }
  return { header, records }
}

/** A whole BCF as VCF text, from the file's decompressed contents. */
export function bcfToVcf(bytes: Uint8Array) {
  const { header, records } = parseBcf(bytes)
  return header.text + records.map(r => `${r.toString()}\n`).join('')
}
