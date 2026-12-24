# @gmod/bcf

[![NPM version](https://img.shields.io/npm/v/@gmod/bcf.svg?style=flat-square)](https://npmjs.org/package/@gmod/bcf)
![Build Status](https://img.shields.io/github/actions/workflow/status/GMOD/bcf-js/publish.yml?branch=main)

Read BCF2 files, the binary form of VCF, by region through their CSI index.

## Install

```bash
npm install @gmod/bcf
```

## Usage

```typescript
import { BcfFile } from '@gmod/bcf'

// the index is assumed at path + '.csi', where `bcftools index` writes it
const bcf = new BcfFile({ path: 'calls.bcf' })

// 0-based half-open
const records = await bcf.getRecords('chr1', 10_000, 20_000)
for (const record of records) {
  console.log(record.CHROM, record.POS, record.REF, record.ALT, record.INFO.AF)
}
```

For a remote file, pass filehandles from
[`@gmod/range-cache-filehandle`](https://github.com/GMOD/range-cache-filehandle),
which merges neighboring reads into one request. A bare `url` sends one request
per read.

```typescript
import { RemoteFileWithRangeCache } from '@gmod/range-cache-filehandle'

const bcf = new BcfFile({
  filehandle: new RemoteFileWithRangeCache('https://example.com/calls.bcf'),
  csiFilehandle: new RemoteFileWithRangeCache(
    'https://example.com/calls.bcf.csi',
  ),
})
```

A record answers the same fields and methods as a `Variant` from
[`@gmod/vcf`](https://github.com/GMOD/vcf-js), so code that reads one reads the
other. See [docs/api.md](docs/api.md).

## Reading many samples

BCF stores each FORMAT field for all samples together, as fixed-width numbers.
Reading one field steps over the others without looking at them.

```typescript
// each sample's genotype, as an index into the site's distinct genotypes
const { codes, genotypes } = record.genotypeCodes()
genotypes[codes[0]] // '0|1', the first sample's

// a numeric field over every sample, NaN where missing
const { values, valuesPerSample } = record.formatNumbers('GQ')
```

## Limits

- The BCF must be bgzipped (`bcftools view -Ob`) and have a CSI index. BCF has
  no other index.
- BCF1, which samtools wrote before 2013, is not read.

## License

MIT
