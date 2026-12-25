# API

## `new BcfFile(options)`

| option                                 | meaning                                                                                                     |
| -------------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| `filehandle`, `path` or `url`          | The BCF. A filehandle is any `generic-filehandle2` one.                                                     |
| `csiFilehandle`, `csiPath` or `csiUrl` | The index. Defaults to `path` or `url` with `.csi` appended; required beside a `filehandle`.                |
| `chunkCacheSize`                       | Decompressed bytes to keep between queries. Default 1GB.                                                    |
| `chunkCacheIdleTimeoutMs`              | Drop a chunk nothing has read for this long. Default 3 minutes; `0` keeps it until `chunkCacheSize` evicts. |
| `chunkCacheBudget`                     | A `@gmod/shared-read-cache` budget shared with other files, in decompressed bytes.                          |
| `bgzfWorkerPool`                       | A `@gmod/bgzf-filehandle` worker pool, or the promise of one, to inflate chunks on.                         |

Every method below takes a last argument `{ signal, onProgress }`. An abort
rejects that call alone. `onProgress(bytesDownloaded, totalBytes)` counts
compressed bytes.

- `getRecords(refName, start, end)`: the records overlapping `[start, end)`,
  0-based, in file order. A `refName` the header lacks yields none.
- `getHeader()`: the `BcfHeader`.
- `getReferenceSequenceNames()`: the contigs that have records, in header order.
- `lineCount(refName)`: the number of records on a contig, from the index.
- `bytesForRegions(regions)`: compressed bytes that reading
  `{ refName, start, end }[]` takes, from the index.
- `clearChunkCache()`: drop every cached chunk.

## Whole files

These take a file's decompressed bytes and need no index.

- `isBcf(bytes)`: whether the bytes open a BCF.
- `parseBcf(bytes)`: `{ header, records }`, every record in file order. A
  record's `fileOffset` is its offset into `bytes`. A file cut off partway
  throws.
- `bcfToVcf(bytes)`: the file as VCF text.

## `BcfHeader`

- `text`: the VCF header, as `bcftools view -h` prints it.
- `parser`: an `@gmod/vcf` parser over that header, for `getMetadata()`.
- `samples`: sample names in column order.
- `strings`, `contigs`: names by the number records give them.
- `refId(refName)`: a contig's number, or -1.

## `BcfRecord`

A record is a view into its chunk's decompressed bytes. Queries that read the
same chunk get the same objects, so treat a record as read-only. Holding one
keeps its whole chunk in memory.

`CHROM`, `POS`, `ID`, `REF`, `ALT`, `QUAL`, `FILTER`, `INFO`, `FORMAT`,
`sampleNames`, `SAMPLES()`, `GENOTYPES()`, `processGenotypes(callback)`,
`processFormatFields(keys, callback)` and `toJSON()` are as in
[`Variant`](https://github.com/GMOD/vcf-js/blob/main/docs/api.md). Two details
differ:

- The string that `processGenotypes` and `processFormatFields` report ranges
  into holds the record's distinct values, not its line.
- A field a sample leaves off the end of its VCF column reads `.`, since BCF has
  no way to leave one out.

BCF adds:

- `start`, `end`: 0-based half-open span, from the reference length the record
  stores.
- `infoValue(key)`: one INFO field, without decoding the rest.
- `genotypeCodes()`: `{ codes, genotypes }`, where `genotypes[codes[i]]` is
  sample `i`'s genotype. Undefined where FORMAT has no GT.
- `formatNumbers(key)`: `{ values, valuesPerSample }`, a numeric field over
  every sample in turn, `NaN` where missing. Undefined where the record lacks
  the field or it holds text.
- `refId`: the contig's number.
- `fileOffset`: the record's virtual offset, unique within the file.
- `byteLength`: the record's decompressed size.
- `toString()`: the record as a line of VCF.

BCF stores a float in 32 bits. A value reads as the shortest decimal that names
the same float, so 0.1 reads as 0.1. bcftools prints six significant digits, so
it writes 1234567 as `1.23457e+06` where this library writes `1234567`.
