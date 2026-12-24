# Contributing

## Development

```sh
pnpm install
pnpm test
pnpm build
```

Use `pnpm version patch/minor/major` to release — it runs lint, format, types,
tests and build, regenerates CHANGELOG.md with git-cliff, then pushes the
version tag which triggers the publish workflow.

`test/data/*.bcf` are fixtures `bcftools view -Ob` wrote, each beside a gzipped
copy of what `bcftools view` prints for it, which the tests compare against.
Regenerate the pair together.

## Publishing

Releases publish automatically via GitHub Actions using npm trusted publishing
(OIDC, no stored token). The publish job needs `id-token: write`; trusted
publishing attaches provenance without a `--provenance` flag.

To set up a new package:
`npm trust github <pkg> --file publish.yml --repo GMOD/<repo> --allow-publish`
(requires npm >=11.15.0 and 2FA).

Once npm publish succeeds, the `release` job creates the GitHub release for the
tag, taking its notes from that version's CHANGELOG.md section.
`scripts/release-notes.sh` extracts the section, so run the script with a
version to preview a release's notes.
