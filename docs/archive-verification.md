# Verify a collection of saved reports

[ProtTimbre overview](../README.md)

The offline `verify` command accepts one or more saved assessment directories
or ZIP archives. Each source must contain one report with its original
`manifest.json` and tables. A standalone TSV file has no manifest.

With several sources, the summary shows overall coverage and a separate
status for each report. The verifier reads existing files without changing
them. It combines counts only. The original records stay in their archives.

## Which reports can be combined?

- Each report must pass the same file and checksum checks as a single report.
  A ZIP may contain a surrounding folder. The verifier reads gzip files
  directly and checks the uncompressed table bytes.
- All manifests must record the same ProtTimbre version. This check compares
  the saved versions, independently of the installed version.
- Each pair of `job` and `chain` identifiers must be unique across the
  collection. Including a directory and a zipped copy of it would double
  the counts, so the verifier rejects that combination.

If any source fails these checks, verification stops with exit status 1.
An error such as `Source 2` refers to the second input. The verifier leaves
existing exports intact and publishes no partial report.

## Read the totals

Coverage uses the sum of the available counts divided by the sum of the
possible counts. For example, reports covering 1 of 2 and 8 of 10 entries
give 9 of 12 overall (75%). Measurements are counted separately.
Coverage describes the availability of data. It cannot establish accuracy
or comparability across reports.

| Source status | Meaning |
| --- | --- |
| `complete` | Every row is complete. |
| `partial` | Some expected values are present and some are missing. |
| `none` | No expected values are present. |
| `failed` | A tool failed in the original report. This status takes precedence over coverage. |

An intact archive can record a previous failure. In that case the verifier
still publishes the summary and returns 2. Otherwise, `--require-all` returns
3 when any row is incomplete. A successful check returns 0.

## Export files

The `--json` summary lists sources in input order, starting at 1. The
`--out` destination must be a new directory outside all source directories.
The export uses source numbers and checksums in place of local paths.

| File | Contents |
| --- | --- |
| `index.html` | Offline report with a coverage figure and a breakdown by source |
| `coverage.svg` | Figure showing the pooled counts |
| `coverage.tsv` | Coverage, measurements and missing values by property |
| `sources.tsv` | Source number, version, status, counts, failed tools and original table checksums |
| `summary.json` | Combined coverage, common version, failed tools and the ordered `sources` array |
| `SHA256SUMS` | Checksums of the other exported files |

The checksums in `sources.tsv` describe the input tables. Those in
`SHA256SUMS` describe the export. File agreement relies on trusted manifests.

For one source, the original five-file export and JSON format remain
unchanged. The JSON contains `verified_files` and the export omits
`sources.tsv`.
