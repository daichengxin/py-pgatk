# Changelog

## [v0.1.0](https://github.com/bigbio/pgatk/tree/v0.1.0) (2026-12-17)

**Breaking changes / migration:**

- `pgatk` is now a Rust-only distribution. The Python package, Python API,
  `pip install pgatk`, PyO3 bindings, and `pgatk spectrumai` were removed.
  The legacy PyPI `pgatk` 0.0.27 project is frozen and no longer maintained;
  install this release from the Docker image (`ghcr.io/bigbio/pgatk:0.1.0`),
  a GitHub release binary, or `cargo install --path rust/crates/pgatk --locked`.
- Spectrum-based variant validation moved to `onsite variant` in
  [bigbio/onsite](https://github.com/bigbio/onsite).
- Decoy generation moved to `andes database` in
  [bigbio/andes](https://github.com/bigbio/andes); use
  `--decoy-strategy protein-reverse|protein-shuffle|decoypyrat|pgdbdeep` to
  select one of the byte-compatible pgatk algorithms.

**Fixed / improved:**

- Downloader HTTP client now honours `HTTP_PROXY`/`HTTPS_PROXY`/`NO_PROXY`
  and the operating-system CA store; COSMIC S3 errors redact pre-signed URLs
  and transfers have read/write timeouts.
- All downloaders exit non-zero when any requested file fails; GENCODE URLs
  include the release number and GRCh37 Ensembl paths/GTF names are correct.
- Minus-strand partial-codon variants are skipped without frameshifting or
  returning a reversed reference sequence.
- cBioPortal study matching is exact (including `all`) and
  `-th/--multithreading` downloads studies in parallel.
- `export-fasta` limits combinations per protein (warning and truncation
  instead of aborting), restricts combinations to a 50-aa peptide window,
  reconstructs sequences on export, and writes atomically; the graph directory
  itself is published atomically with compressed, sorted Parquet tables and
  schema-version footer metadata.
- Graph alteration ids use the source-independent accession plus sequence MD5;
  COSMIC retains many-to-one origins; VCF records phased calls without `PS`
  under record-local phase sets; graph metadata records the full reference
  proteome MD5 plus inferred assembly/annotation release.
- Five-prime incomplete CDS VCF/ClinVar indels (issue #109) now retain and strip
  the partial-codon phase consistently on both strands.
- `blast_get_position` reads `-c/--config_file` and orders NaN USI values
  safely; malformed `CDS=` headers are rejected and non-IUPAC cancer-genome
  insertions skip the record instead of aborting.
- Downloaders verify Ensembl `CHECKSUMS` and NCBI MD5 checksums, retry with
  backoff, remove `.part` files on failure, and no longer silently rewrite
  arbitrary `ftp://` URLs. COSMIC credentials can come from `COSMIC_USER` /
  `COSMIC_PASSWORD` or an interactive prompt, and redirects strip auth headers.
- CI pins Rust 1.88 (MSRV tested explicitly), release artifacts include SHA-256
  checksums and tag/version validation, and the Docker image builds for amd64
  and arm64. Added the README Python-to-Rust migration table and final Python
  bridge source under `compat/py-pgatk`; removed Python lint configs and
  sanitized the human-scale benchmark report.
- Added GitHub release workflow for Linux and macOS (x86_64 and arm64)
  binaries.

## [v0.0.24](https://github.com/bigbio/pgatk/tree/v0.0.24) (2024-04-19)

**Implemented enhancements:**

- change var\_prefix [\#66](https://github.com/bigbio/pgatk/issues/66)

## [v0.0.23](https://github.com/bigbio/pgatk/tree/v0.0.23) (2022-07-07)

## [v0.0.22](https://github.com/bigbio/pgatk/tree/v0.0.22) (2022-06-21)

## [v0.0.21](https://github.com/bigbio/pgatk/tree/v0.0.21) (2022-06-17)

**Implemented enhancements:**

- gffread fasta generated file uses space and semicolon [\#59](https://github.com/bigbio/pgatk/issues/59)

**Fixed bugs:**

- Write urls for download into file instead of downloading  [\#61](https://github.com/bigbio/pgatk/issues/61)
- changing values in the config files have no effect [\#58](https://github.com/bigbio/pgatk/issues/58)

## [v0.0.20](https://github.com/bigbio/pgatk/tree/v0.0.20) (2022-05-10)

**Implemented enhancements:**

- Implementation of Class FDR [\#56](https://github.com/bigbio/pgatk/issues/56)
- Cleaning the code [\#50](https://github.com/bigbio/pgatk/issues/50)

**Fixed bugs:**

- pyVCF reader deprecated only supported for py3.6  [\#55](https://github.com/bigbio/pgatk/issues/55)

**Closed issues:**

- Fasta input for vcf-to-proteindb [\#29](https://github.com/bigbio/pgatk/issues/29)

## [v0.0.19](https://github.com/bigbio/pgatk/tree/v0.0.19) (2021-03-31)

## [v0.0.18](https://github.com/bigbio/pgatk/tree/v0.0.18) (2021-03-30)

**Fixed bugs:**

- Downloading all the cBioPortal experiments failing  [\#20](https://github.com/bigbio/pgatk/issues/20)

## [v0.0.17](https://github.com/bigbio/pgatk/tree/v0.0.17) (2021-03-12)

## [v0.0.16](https://github.com/bigbio/pgatk/tree/v0.0.16) (2021-03-06)

## [v0.0.15](https://github.com/bigbio/pgatk/tree/v0.0.15) (2021-02-17)

## [v0.0.14](https://github.com/bigbio/pgatk/tree/v0.0.14) (2021-02-15)

## [v0.0.13](https://github.com/bigbio/pgatk/tree/v0.0.13) (2021-02-15)

## [v0.0.12](https://github.com/bigbio/pgatk/tree/v0.0.12) (2021-02-11)

## [v0.0.11](https://github.com/bigbio/pgatk/tree/v0.0.11) (2021-02-07)

## [v0.0.10](https://github.com/bigbio/pgatk/tree/v0.0.10) (2021-02-05)

**Implemented enhancements:**

- Ensembl release [\#23](https://github.com/bigbio/pgatk/issues/23)
- Add a changelog.md to the project  [\#22](https://github.com/bigbio/pgatk/issues/22)

## [v0.0.9](https://github.com/bigbio/pgatk/tree/v0.0.9) (2021-02-03)

**Implemented enhancements:**

- overlap between config parameters in cgenomes between cosmic and cbioportal downloaders [\#17](https://github.com/bigbio/pgatk/issues/17)
- Major review to the code [\#8](https://github.com/bigbio/pgatk/issues/8)

**Fixed bugs:**

- Error from ENSEMBL URL retry  [\#25](https://github.com/bigbio/pgatk/issues/25)

## [v0.0.8](https://github.com/bigbio/pgatk/tree/v0.0.8) (2021-01-19)

**Implemented enhancements:**

- Cosmic mutations for celllines  [\#28](https://github.com/bigbio/pgatk/issues/28)

## [v0.0.7](https://github.com/bigbio/pgatk/tree/v0.0.7) (2021-01-11)

## [v0.0.6](https://github.com/bigbio/pgatk/tree/v0.0.6) (2020-05-02)

**Implemented enhancements:**

- Add the decoy Sanger tool to the library  [\#19](https://github.com/bigbio/pgatk/issues/19)
- Major refactoring of the library to be more package oriented design [\#13](https://github.com/bigbio/pgatk/issues/13)
- Create / Download Canonical protein fasta file from ENSEMBL  [\#1](https://github.com/bigbio/pgatk/issues/1)



\* *This Changelog was automatically generated by [github_changelog_generator](https://github.com/github-changelog-generator/github-changelog-generator)*
