// BCF2's atomic types (VCFv4.5 §6.3.3)
const NULL = 0
export const INT8 = 1
export const INT16 = 2
export const INT32 = 3
export const FLOAT = 5
export const CHAR = 7

const textDecoder = new TextDecoder()

/** Bytes one value of a BCF type takes. */
export function sizeOfType(type: number) {
  switch (type) {
    case NULL:
      return 0
    case INT8:
    case CHAR:
      return 1
    case INT16:
      return 2
    case INT32:
    case FLOAT:
      return 4
    default:
      throw new Error(`malformed BCF: unknown value type ${type}`)
  }
}

/** A run of decompressed bytes and a view over the same range. */
export interface Block {
  bytes: Uint8Array
  view: DataView
}

/** Marks the end of a vector shorter than the slot it is stored in. */
export const END_OF_VECTOR = Symbol('end of vector')

/**
 * The integer or float at `offset`: undefined where the file holds MISSING,
 * and `END_OF_VECTOR` past the last value of a short vector.
 */
export function readNumber({ view }: Block, offset: number, type: number) {
  if (type === FLOAT) {
    // both sentinels are NaNs, told from a real NaN by their bits alone
    const bits = view.getUint32(offset, true)
    return bits === 0x7f800001
      ? undefined
      : bits === 0x7f800002
        ? END_OF_VECTOR
        : shortestFloat(view.getFloat32(offset, true))
  }
  const value = readInt(view, offset, type)
  const missing = type === INT8 ? -0x80 : type === INT16 ? -0x8000 : -0x80000000
  return value === missing
    ? undefined
    : value === missing + 1
      ? END_OF_VECTOR
      : value
}

/** The raw integer at `offset`, its sentinels included. */
export function readInt(view: DataView, offset: number, type: number) {
  switch (type) {
    case INT8:
      return view.getInt8(offset)
    case INT16:
      return view.getInt16(offset, true)
    case INT32:
      return view.getInt32(offset, true)
    default:
      throw new Error(`malformed BCF: type ${type} where an integer belongs`)
  }
}

/**
 * The double with the fewest digits that rounds to the same float32, so a
 * value written 0.1 reads as 0.1 and not 0.10000000149011612.
 */
export function shortestFloat(value: number) {
  // a float32 holds every integer up to 2^24, and only some past it
  if (
    !Number.isFinite(value) ||
    (Number.isInteger(value) && Math.abs(value) <= 2 ** 24)
  ) {
    return value
  }
  // nine significant digits identify any float32
  for (let digits = 6; digits < 9; digits++) {
    const rounded = +value.toPrecision(digits)
    if (Math.fround(rounded) === value) {
      return rounded
    }
  }
  return +value.toPrecision(9)
}

// htslib writes inf and nan, and the spec allows INFINITY too, in any case
const INFINITE = /^([+-]?)inf(?:inity)?$/i

/** The number VCF text spells. */
export function textToNumber(text: string) {
  const infinite = INFINITE.exec(text)
  return infinite ? (infinite[1] === '-' ? -Infinity : Infinity) : +text
}

/** A number as VCF text spells it. */
export function numberToText(value: number | undefined) {
  return value === undefined
    ? '.'
    : Number.isNaN(value)
      ? 'nan'
      : value === Infinity
        ? 'inf'
        : value === -Infinity
          ? '-inf'
          : Object.is(value, -0)
            ? '-0'
            : String(value)
}

/** Text in `[start, end)`, up to the first NUL a short string is padded with. */
export function readText(bytes: Uint8Array, start: number, end: number) {
  // TextDecoder's fixed cost is most of the time on the short ASCII strings a
  // record is full of
  if (end - start <= 24) {
    let text = ''
    for (let i = start; i < end; i++) {
      const c = bytes[i]!
      if (c === 0) {
        return text
      }
      if (c > 127) {
        return decodeText(bytes, start, end)
      }
      text += String.fromCharCode(c)
    }
    return text
  }
  return decodeText(bytes, start, end)
}

function decodeText(bytes: Uint8Array, start: number, end: number) {
  const nul = bytes.subarray(start, end).indexOf(0)
  return textDecoder.decode(
    bytes.subarray(start, nul === -1 ? end : start + nul),
  )
}

/** Values of one type back to back, as a type descriptor announces them. */
export interface TypedVector {
  type: number
  length: number
  /** offset of the first value */
  start: number
  /** offset just past the last value */
  end: number
}

/**
 * Read the type descriptor at `offset`. `count` vectors of that shape follow
 * it: one for a site field, one per sample for a FORMAT field.
 */
export function readTypedVector(
  { bytes, view }: Block,
  offset: number,
  count = 1,
): TypedVector {
  const descriptor = bytes[offset]!
  const type = descriptor & 0xf
  let length = descriptor >> 4
  let start = offset + 1
  // 15 says the length did not fit and follows as an integer of its own
  if (length === 15) {
    const lengthType = bytes[start]! & 0xf
    length = readInt(view, start + 1, lengthType)
    start += 1 + sizeOfType(lengthType)
  }
  const end = start + length * sizeOfType(type) * count
  if (length < 0 || end > bytes.length) {
    throw new Error('malformed BCF: a field runs past the end of its record')
  }
  return { type, length, start, end }
}

/** The vector's values as VCF text, comma-separated. */
export function vectorToText(
  block: Block,
  { type, length }: TypedVector,
  start: number,
) {
  const size = sizeOfType(type)
  if (type === CHAR) {
    // htslib's bcf_str_missing
    return length === 1 && block.bytes[start] === 7
      ? '.'
      : readText(block.bytes, start, start + length) || '.'
  }
  let text = ''
  for (let i = 0; i < length && size > 0; i++) {
    const value = readNumber(block, start + i * size, type)
    if (value === END_OF_VECTOR) {
      break
    }
    text += (i > 0 ? ',' : '') + numberToText(value)
  }
  return text || '.'
}
