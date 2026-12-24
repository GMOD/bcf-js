import { readFileSync } from 'node:fs'
import { fileURLToPath } from 'node:url'
import { gunzipSync } from 'node:zlib'

import VCFParser from '@gmod/vcf'

import { BcfFile } from '../src/index.ts'

import type { BcfFileOptions } from '../src/index.ts'

export function dataPath(name: string) {
  return fileURLToPath(new URL(`data/${name}`, import.meta.url))
}

/** `name`.bcf, and the same records as `bcftools view` prints them. */
export function openFixture(name: string, opts: BcfFileOptions = {}) {
  const text = gunzipSync(readFileSync(dataPath(`${name}.vcf.gz`))).toString()
  const lines = text.split('\n').filter(Boolean)
  const headerLines = lines.filter(line => line.startsWith('#'))
  const parser = new VCFParser({ header: headerLines.join('\n') })
  const vcfLines = lines.slice(headerLines.length)
  return {
    bcf: new BcfFile({ path: dataPath(`${name}.bcf`), ...opts }),
    headerText: `${headerLines.join('\n')}\n`,
    vcfLines,
    variants: vcfLines.map(line => parser.parseLine(line)),
  }
}

/** Every record of the file, contig by contig in the order they are stored. */
export async function allRecords(bcf: BcfFile) {
  const names = await bcf.getReferenceSequenceNames()
  const perContig = await Promise.all(
    names.map(name => bcf.getRecords(name, 0, 2 ** 31)),
  )
  return perContig.flat().sort((a, b) => a.fileOffset - b.fileOffset)
}

/**
 * Rewrite every number bcftools prints with `%g` in one spelling. It keeps six
 * significant digits and this library all a float32 has.
 */
export function sixDigits(text: string) {
  return text.replaceAll(
    /(?<=[\t,=:;]|^)-?\d+(?:\.\d+)?(?:e[+-]?\d+)?(?=[\t,:;]|$)/g,
    n => (/[.e]/.test(n) ? String(+(+n).toPrecision(6)) : n),
  )
}
