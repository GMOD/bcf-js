import {
  CHAR,
  END_OF_VECTOR,
  numberToText,
  readInt,
  readNumber,
  readText,
  readTypedVector,
  shortestFloat,
  sizeOfType,
  vectorToText,
} from './typedValue.ts'

import type { BcfHeader } from './header.ts'
import type { Block, TypedVector } from './typedValue.ts'
import type {
  FormatFieldsCallback,
  GenotypeCallback,
  InfoValue,
  Samples,
} from '@gmod/vcf'

// the two lengths every record opens with
const LENGTHS_BYTES = 8
// CHROM through n_fmt/n_sample, ahead of ID
const FIXED_BYTES = 24
const MISSING_FLOAT = 0x7f800001

// distinct values a linear scan looks through before a Map takes over
const MEMO_SIZE = 16

/** Each sample's genotype as an index into the site's distinct genotypes. */
export interface GenotypeCodes {
  codes: Uint32Array
  genotypes: string[]
}

/** One numeric FORMAT field over every sample. */
export interface FormatNumbers {
  /** `valuesPerSample` entries for each sample in turn; NaN where missing. */
  values: Float64Array
  valuesPerSample: number
}

function decodePercent(text: string) {
  if (!text.includes('%')) {
    return text
  }
  try {
    return decodeURIComponent(text)
  } catch {
    return text
  }
}

/**
 * One BCF record. It answers what `@gmod/vcf`'s `Variant` answers for the same
 * line of VCF, so code written against one reads the other.
 *
 * A view into its chunk's decompressed bytes, shared by every query that reads
 * the chunk: treat it as read-only.
 */
export class BcfRecord {
  private readonly block: Block
  private readonly header: BcfHeader
  private readonly infoStart: number
  private readonly infoCount: number
  private readonly formatStart: number
  private readonly formatCount: number
  private readonly sampleCount: number
  private parsedInfo?: Record<string, InfoValue>
  private formatColumns?: Map<string, TypedVector>

  /** Virtual file offset of the record, unique within the file. */
  readonly fileOffset: number
  /** Decompressed size of the record. */
  readonly byteLength: number
  /** Number of the contig in `BcfHeader.contigs`. */
  readonly refId: number
  /** 0-based start. */
  readonly start: number
  /** 0-based exclusive end, from the length on the reference BCF stores. */
  readonly end: number

  readonly CHROM: string
  readonly POS: number
  readonly ID: string[] | undefined
  readonly REF: string
  readonly ALT: string[] | undefined
  readonly QUAL: number | undefined
  readonly FILTER: string | string[] | undefined

  /**
   * @internal `offset` is where the record's two length words start in `block`,
   * which holds the whole record.
   */
  constructor(
    header: BcfHeader,
    block: Block,
    offset: number,
    fileOffset: number,
  ) {
    const { bytes, view } = block
    this.header = header
    this.block = block
    this.fileOffset = fileOffset
    const sharedLength = view.getUint32(offset, true)
    this.byteLength =
      LENGTHS_BYTES + sharedLength + view.getUint32(offset + 4, true)

    const fixed = offset + LENGTHS_BYTES
    this.refId = view.getInt32(fixed, true)
    this.start = view.getInt32(fixed + 4, true)
    this.end = this.start + Math.max(1, view.getInt32(fixed + 8, true))
    this.infoCount = view.getUint16(fixed + 16, true)
    const alleleCount = view.getUint16(fixed + 18, true)
    const sampleWord = view.getUint32(fixed + 20, true)
    this.sampleCount = sampleWord & 0xffffff
    this.formatCount = sampleWord >>> 24
    this.formatStart = fixed + sharedLength

    const chrom = header.contigs[this.refId]
    if (chrom === undefined) {
      throw new Error(`malformed BCF: no contig ${this.refId} in the header`)
    }
    if (this.sampleCount > 0 && this.sampleCount !== header.samples.length) {
      throw new Error(
        `malformed BCF: a record has ${this.sampleCount} samples and the header ${header.samples.length}`,
      )
    }
    this.CHROM = chrom
    this.POS = this.start + 1
    this.QUAL =
      view.getUint32(fixed + 12, true) === MISSING_FLOAT
        ? undefined
        : shortestFloat(view.getFloat32(fixed + 12, true))

    const id = readTypedVector(block, fixed + FIXED_BYTES)
    const idText = readText(bytes, id.start, id.end)
    this.ID = idText === '' || idText === '.' ? undefined : idText.split(';')

    let pos = id.end
    const alleles: string[] = []
    for (let i = 0; i < alleleCount; i++) {
      const allele = readTypedVector(block, pos)
      alleles.push(readText(bytes, allele.start, allele.end))
      pos = allele.end
    }
    this.REF = alleles[0] ?? '.'
    this.ALT = alleles.length > 1 ? alleles.slice(1) : undefined

    const filter = readTypedVector(block, pos)
    const filters: string[] = []
    const filterSize = sizeOfType(filter.type)
    for (let i = 0; i < filter.length; i++) {
      filters.push(
        this.nameOf(readInt(view, filter.start + i * filterSize, filter.type)),
      )
    }
    this.FILTER =
      filters.length === 0
        ? undefined
        : filters.length === 1 && filters[0] === 'PASS'
          ? 'PASS'
          : filters
    this.infoStart = filter.end
  }

  private nameOf(number: number) {
    const name = this.header.strings[number]
    if (name === undefined) {
      throw new Error(`malformed BCF: no dictionary entry ${number}`)
    }
    return name
  }

  // a key is a typed vector of one integer
  private readKey(offset: number) {
    const key = readTypedVector(this.block, offset)
    return {
      name: this.nameOf(readInt(this.block.view, key.start, key.type)),
      end: key.end,
    }
  }

  private *infoFields() {
    let pos = this.infoStart
    for (let i = 0; i < this.infoCount; i++) {
      const { name, end } = this.readKey(pos)
      const vector = readTypedVector(this.block, end)
      pos = vector.end
      yield [name, vector] as const
    }
  }

  private readInfoValue(name: string, vector: TypedVector): InfoValue {
    const { type, length, start } = vector
    if (length === 0 || this.header.infoMeta[name]?.Type === 'Flag') {
      return true
    }
    if (type === CHAR) {
      const text = readText(this.block.bytes, start, vector.end)
      return text === ''
        ? true
        : text
            .split(',')
            .map(v => (v === '.' || v === '' ? undefined : decodePercent(v)))
    }
    const size = sizeOfType(type)
    const values: (number | undefined)[] = []
    for (let i = 0; i < length; i++) {
      const value = readNumber(this.block, start + i * size, type)
      if (value === END_OF_VECTOR) {
        break
      }
      values.push(value)
    }
    return values
  }

  /** Every INFO field, decoded on first read. */
  get INFO() {
    if (!this.parsedInfo) {
      const info: Record<string, InfoValue> = {}
      for (const [name, vector] of this.infoFields()) {
        info[name] = this.readInfoValue(name, vector)
      }
      this.parsedInfo = info
    }
    return this.parsedInfo
  }

  /** One INFO field, without decoding the rest. */
  infoValue(key: string) {
    for (const [name, vector] of this.infoFields()) {
      if (name === key) {
        return this.readInfoValue(name, vector)
      }
    }
    return undefined
  }

  // Where each FORMAT field's values lie. BCF stores a field's values for all
  // samples together, so finding one steps over whole fields.
  private get columns() {
    if (!this.formatColumns) {
      const columns = new Map<string, TypedVector>()
      let pos = this.formatStart
      for (let i = 0; i < this.formatCount; i++) {
        const { name, end } = this.readKey(pos)
        const vector = readTypedVector(this.block, end, this.sampleCount)
        columns.set(name, vector)
        pos = vector.end
      }
      this.formatColumns = columns
    }
    return this.formatColumns
  }

  /** The FORMAT keys joined by `:`, undefined where the file has no samples. */
  get FORMAT() {
    return this.header.samples.length === 0
      ? undefined
      : [...this.columns.keys()].join(':') || '.'
  }

  /** Header sample names, in column order. */
  get sampleNames() {
    return this.header.samples
  }

  private genotypeText({ type, length }: TypedVector, start: number) {
    const { view } = this.block
    const size = sizeOfType(type)
    let text = ''
    let ploidy = 0
    let anyUnphased = false
    let first = 0
    for (; ploidy < length; ploidy++) {
      const offset = start + ploidy * size
      const number = readNumber(this.block, offset, type)
      if (number === END_OF_VECTOR) {
        break
      }
      const value = number === undefined ? 0 : readInt(view, offset, type)
      // each allele is (index + 1) << 1, the low bit its phase with the last
      if (ploidy === 0) {
        first = value
      } else {
        text += value & 1 ? '|' : '/'
        anyUnphased ||= !(value & 1)
      }
      text += value >> 1 ? String((value >> 1) - 1) : '.'
    }
    if (ploidy === 0) {
      return '.'
    }
    // SYNC: htslib vcf.c bcf_format_gt_v2, which writes the first allele's
    // phase only where a reader would infer the other one
    if (this.header.explicitFirstPhase) {
      if (first & 1) {
        return (ploidy > 1 ? anyUnphased : first >> 1 === 0) ? `|${text}` : text
      }
      return (ploidy > 1 ? !anyUnphased : first !== 0) ? `/${text}` : text
    }
    return text
  }

  private cellText(name: string, column: TypedVector, start: number) {
    return name === 'GT'
      ? this.genotypeText(column, start)
      : vectorToText(this.block, column, start)
  }

  /**
   * Code each sample's value of a field against the distinct ones. A site
   * repeats a few values over all its samples, so most are answered by
   * comparing their bytes as one integer and never become text.
   */
  private internColumn(name: string, column: TypedVector) {
    const { bytes, view } = this.block
    const { sampleCount } = this
    const codes = new Uint32Array(sampleCount)
    const texts: string[] = []
    const stride = column.length * sizeOfType(column.type)

    if (stride === 0 || stride > 4) {
      const codeByText = new Map<string, number>()
      for (let i = 0; i < sampleCount; i++) {
        const text = this.cellText(name, column, column.start + i * stride)
        let code = codeByText.get(text)
        if (code === undefined) {
          code = texts.length
          texts.push(text)
          codeByText.set(text, code)
        }
        codes[i] = code
      }
      return { codes, texts }
    }

    const memo = new Int32Array(MEMO_SIZE)
    let overflow: Map<number, number> | undefined
    for (let i = 0, at = column.start; i < sampleCount; i++, at += stride) {
      const key =
        stride === 2
          ? bytes[at]! | (bytes[at + 1]! << 8)
          : stride === 1
            ? bytes[at]!
            : stride === 4
              ? view.getInt32(at, true)
              : bytes[at]! | (bytes[at + 1]! << 8) | (bytes[at + 2]! << 16)
      const seen = Math.min(texts.length, MEMO_SIZE)
      let code = 0
      while (code < seen && memo[code] !== key) {
        code++
      }
      if (code === seen) {
        const known = overflow?.get(key)
        if (known === undefined) {
          code = texts.length
          texts.push(this.cellText(name, column, at))
          if (code < MEMO_SIZE) {
            memo[code] = key
          } else {
            overflow ??= new Map()
            overflow.set(key, code)
          }
        } else {
          code = known
        }
      }
      codes[i] = code
    }
    return { codes, texts }
  }

  /**
   * Every sample's genotype as a code into the site's distinct genotypes, or
   * undefined where FORMAT has no GT.
   */
  genotypeCodes(): GenotypeCodes | undefined {
    const column = this.columns.get('GT')
    if (!column) {
      return undefined
    }
    const { codes, texts } = this.internColumn('GT', column)
    return { codes, genotypes: texts }
  }

  /**
   * A numeric FORMAT field over every sample, or undefined where the record
   * has no such field or it holds text.
   */
  formatNumbers(key: string): FormatNumbers | undefined {
    const column = this.columns.get(key)
    if (!column || column.type === CHAR || key === 'GT') {
      return undefined
    }
    const { type, length, start } = column
    const size = sizeOfType(type)
    const count = this.sampleCount * length
    const values = new Float64Array(count)
    for (let i = 0; i < count; i++) {
      const value = readNumber(this.block, start + i * size, type)
      values[i] =
        value === undefined || value === END_OF_VECTOR ? Number.NaN : value
    }
    return { values, valuesPerSample: length }
  }

  /** Each sample's genotype by name; empty where FORMAT has no GT. */
  GENOTYPES() {
    const genotypes = Object.create(null) as Record<string, string>
    const coded = this.genotypeCodes()
    if (coded) {
      for (const [i, code] of coded.codes.entries()) {
        genotypes[this.header.samples[i]!] = coded.genotypes[code]!
      }
    }
    return genotypes
  }

  /**
   * Every FORMAT field of every sample, as `Variant.SAMPLES()` reports them.
   * Goes by way of the VCF text, so prefer the methods above on a file with
   * many samples.
   */
  SAMPLES(): Samples {
    return this.header.parser.parseLine(this.toString()).SAMPLES()
  }

  /**
   * Report each sample's genotype as a range, as `Variant.processGenotypes`
   * does. The string is the same for the whole record: its distinct genotypes
   * end to end, so equal genotypes come as equal ranges.
   */
  processGenotypes(callback: GenotypeCallback) {
    this.processFormatFields(['GT'], (str, ranges, sampleIdx) =>
      callback(str, ranges[0]!, ranges[1]!, sampleIdx),
    )
  }

  /**
   * Report named FORMAT fields as ranges, as `Variant.processFormatFields`
   * does. `ranges` is reused between samples.
   */
  processFormatFields(keys: string[], callback: FormatFieldsCallback) {
    let str = ''
    const fields = keys.flatMap((key, k) => {
      const column = this.columns.get(key)
      if (!column) {
        return []
      }
      const { codes, texts } = this.internColumn(key, column)
      // text t spans [bounds[t], bounds[t + 1])
      const bounds = new Int32Array(texts.length + 1)
      for (const [t, text] of texts.entries()) {
        bounds[t] = str.length
        str += text
      }
      bounds[texts.length] = str.length
      return [{ k, codes, bounds }]
    })
    if (fields.length === 0) {
      return
    }
    const ranges = new Int32Array(keys.length * 2).fill(-1)
    for (let i = 0; i < this.sampleCount; i++) {
      for (const { k, codes, bounds } of fields) {
        const code = codes[i]!
        ranges[k * 2] = bounds[code]!
        ranges[k * 2 + 1] = bounds[code + 1]!
      }
      callback(str, ranges, i)
    }
  }

  private infoText() {
    const fields: string[] = []
    for (const [name, vector] of this.infoFields()) {
      fields.push(
        vector.length === 0
          ? name
          : `${name}=${vectorToText(this.block, vector, vector.start)}`,
      )
    }
    return fields.join(';') || '.'
  }

  /** The record as a line of VCF, with no line terminator. */
  toString() {
    const { FORMAT, FILTER } = this
    const cells = [
      this.CHROM,
      this.POS,
      this.ID?.join(';') ?? '.',
      this.REF,
      this.ALT?.join(',') ?? '.',
      numberToText(this.QUAL),
      Array.isArray(FILTER) ? FILTER.join(';') : (FILTER ?? '.'),
      this.infoText(),
    ]
    if (FORMAT !== undefined) {
      cells.push(FORMAT)
      const columns = [...this.columns].map(([name, column]) => ({
        name,
        column,
        stride: column.length * sizeOfType(column.type),
      }))
      for (let i = 0; i < this.header.samples.length; i++) {
        cells.push(
          columns
            .map(({ name, column, stride }) =>
              this.cellText(name, column, column.start + i * stride),
            )
            .join(':') || '.',
        )
      }
    }
    return cells.join('\t')
  }

  toJSON() {
    return {
      CHROM: this.CHROM,
      POS: this.POS,
      ID: this.ID,
      REF: this.REF,
      ALT: this.ALT,
      QUAL: this.QUAL,
      FILTER: this.FILTER,
      INFO: this.INFO,
      FORMAT: this.FORMAT,
    }
  }
}
