import { readFileSync } from 'node:fs'

import { unzip } from '@gmod/bgzf-filehandle'
import { expect, test } from 'vitest'

import { parseHeader } from '../src/header.ts'
import { readRecords } from '../src/readRecords.ts'
import { dataPath } from './fixtures.ts'

// a worker pool hands a chunk back in pieces cut anywhere
test('records are the same however the chunk is cut into segments', async () => {
  const bytes = await unzip(readFileSync(dataPath('edge42.bcf')))
  const header = parseHeader(bytes)!
  const view = new DataView(bytes.buffer, bytes.byteOffset)
  const data = bytes.subarray(9 + view.getUint32(5, true))
  const read = (segments: Uint8Array[]) =>
    readRecords(
      {
        segments,
        cpositions: Float64Array.of(0),
        dpositions: Float64Array.of(0),
      },
      0,
      header,
    ).map(r => `${r.fileOffset} ${r.toString()}`)
  const whole = read([data])
  expect(whole).toHaveLength(7)
  for (let size = 1; size < data.length; size++) {
    const segments: Uint8Array[] = []
    for (let at = 0; at < data.length; at += size) {
      segments.push(data.subarray(at, at + size))
    }
    expect(read(segments)).toEqual(whole)
  }
  // a cut-off last record is left out
  expect(read([data.subarray(0, -1)])).toEqual(whole.slice(0, -1))
})
