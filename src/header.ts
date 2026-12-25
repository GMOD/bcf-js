import VCFParser from '@gmod/vcf'

import { readText } from './typedValue.ts'

import type { MetaMap } from '@gmod/vcf'

const FIXED_HEADER_BYTES = 9

/**
 * A BCF header: the VCF header text, and the two dictionaries its records
 * index into in place of names.
 */
export class BcfHeader {
  /** The VCF header, without the `IDX` keys only a BCF carries. */
  readonly text: string
  /** An `@gmod/vcf` parser over the header, for its metadata. */
  readonly parser: VCFParser
  readonly samples: string[]
  /** FILTER, INFO and FORMAT ids, by the number a record gives them. */
  readonly strings: string[]
  /** Contig names, by the number a record or the index gives them. */
  readonly contigs: string[]
  /** @internal */
  readonly infoMeta: MetaMap
  /** @internal VCF 4.4 on spells out a first allele's phase where it matters */
  readonly explicitFirstPhase: boolean

  constructor(rawText: string) {
    const lines = rawText.split(/\r?\n/).filter(Boolean)
    // PASS is entry 0 whether or not the header declares it
    this.strings = ['PASS']
    this.contigs = []
    const stringIds = new Map([['PASS', 0]])
    const contigIds = new Map<string, number>()
    for (const line of lines) {
      const section = /^##(FILTER|INFO|FORMAT|contig)=</.exec(line)?.[1]
      if (section) {
        // quoted text and bracketed lists can hold anything, `,ID=` included
        const keys = line.replaceAll(/"(?:[^"\\]|\\.)*"|\[[^\]]*\]/g, '')
        const id = /[<,]ID=([^,>]+)/.exec(keys)?.[1]?.trim()
        const idx = /[<,]IDX=(\d+)/.exec(keys)?.[1]
        if (id !== undefined) {
          const [names, ids] =
            section === 'contig'
              ? [this.contigs, contigIds]
              : [this.strings, stringIds]
          // with no IDX an id takes the next free number, once: an INFO and a
          // FORMAT of the same name share theirs
          const number =
            idx === undefined ? (ids.get(id) ?? names.length) : +idx
          ids.set(id, number)
          names[number] = id
        }
      }
    }
    this.text = `${lines.map(l => l.replace(/,IDX=\d+>$/, '>')).join('\n')}\n`
    this.parser = new VCFParser({ header: this.text })
    this.samples = this.parser.samples
    this.infoMeta = this.parser.getMetadata('INFO') as MetaMap

    const version = /^##fileformat=VCFv(\d+)\.(\d+)/.exec(rawText)
    this.explicitFirstPhase =
      version !== null && +version[1]! * 1000 + +version[2]! >= 4004
  }

  /** The number records and the index give `refName`, or -1. */
  refId(refName: string) {
    return this.contigs.indexOf(refName)
  }
}

/** Where the records start, from the first bytes of a decompressed BCF. */
export function headerEnd(bytes: Uint8Array) {
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength)
  return FIXED_HEADER_BYTES + view.getUint32(5, true)
}

/**
 * Parse a header off the start of a decompressed BCF, or undefined when
 * `bytes` stops partway through it.
 */
export function parseHeader(bytes: Uint8Array) {
  if (bytes.length < FIXED_HEADER_BYTES) {
    return undefined
  }
  const magic = readText(bytes, 0, 3)
  const major = bytes[3]!
  if (magic !== 'BCF' || major !== 2) {
    throw new Error(
      magic === 'BCF'
        ? `BCF version ${major} is not supported, only BCF2`
        : 'not a BCF file',
    )
  }
  const end = headerEnd(bytes)
  return end > bytes.length
    ? undefined
    : new BcfHeader(readText(bytes, FIXED_HEADER_BYTES, end))
}
