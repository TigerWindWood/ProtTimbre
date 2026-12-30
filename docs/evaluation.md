# Interpreting ProtTimbre results

[Overview](../README.md) · [Model setup](models.md)

## Coordinate input and sequence mapping

`--structure` accepts one PDB, CIF or mmCIF file, including gzip compression, or a directory of such files. Names without suffixes become job IDs. Use unique stems. For a directory without top-level coordinate files the reader also recognizes `job/job_model.cif`. Only the first coordinate model is analyzed. Use a separate file for each conformer to compare multiple conformers. Supply the biological assembly you want to evaluate. Crystal symmetry and assembly operations are never expanded automatically.

`--chain` selects an author chain ID for reporting. Other protein chains remain in the surface calculation. A blank author ID is reported as `_`. Nonprotein components, membranes, ligands, ions, waters and hydrogens are excluded. Each residue uses shared atoms plus the alternate conformer with the greatest summed occupancy. Discarded components may affect surface exposure. Inspect coordinate coverage and incomplete residues before interpreting values.

When available, the parser maps observed residues to the declared SEQRES or entity polymer sequence. For interrupted PDB sequences it prefers author positions that agree with the entire declared index mapping, then uses Gemmi alignment. Repeats and unusual numbering can make missing-residue placement ambiguous. Check `auth_residue` against `seq_position`. Without a declared sequence, `coordinates_only` indicates that terminal truncations may be invisible. An apparent chain break in this mode suppresses sequence predictions unless a matching reference is supplied.

- With `--fasta`, each ID is the first FASTA header token. Use one matching filename per ID, optionally ending in `_model`. Specify `--chain` for a multichain model. One file and one FASTA record may have different names if their sequences agree.
- An explicit reference mismatch fails validation. Noncanonical sequence letters are flagged. Heavy-atom adequacy is a basic check, not full structure validation. CA-only models are excluded from surface calculations. For predicted structures only, `--plddt` reads Cα B values on the 0–100 scale. Do not enable it for experimental B factors.

### Chain and assembly status

`structure_status` describes the selected chain and whether surface calculations were possible. `assembly_status` accounts for every protein chain used in the calculation, including chains hidden by `--chain`. A complete chain may have an incomplete partner, so an `ok` chain can appear in a `partial` assembly. Missing partner coordinates can affect exposure and burial. `insufficient_atoms` means surface values are unavailable. The structure-based Pareto comparison marks rows with either status outside `ok` as `review_structure`.

## Readouts and units

| Output | Meaning |
| --- | --- |
| `MW_Da`, `pI`, `charge` | Average molecular mass in Da, predicted isoelectric point and estimated charge at `charge_pH`, which defaults to 7 |
| `GRAVY`, `aromatic_fraction` | Mean Kyte–Doolittle hydropathy and fraction of aromatic residues |
| `epsilon280_reduced`, `epsilon280_oxidized` | Predicted molar extinction coefficients at 280 nm, in M⁻¹ cm⁻¹, for reduced or paired cysteines |
| `Na4vSS`, `nHS`, `NnHS` | Normalized AGGRESCAN propensity, hotspot count and count per 100 residues. Higher propensity indicates greater sequence-level concern. |
| `sasa_isolated_A2`, `sasa_assembly_A2` | Solvent-accessible area of the selected chain alone and in the supplied set of protein chains, in Å². Coordinates are fixed. |
| `buried_by_partners_A2` | One chain's loss of exposure in the assembly. Summing two chain losses includes both sides of a binary interface. |
| `hydrophobic_sc_*` | Side-chain surface area for A, V, I, L, M, F, W and Y in the two contexts. This explicit residue set is a convention. |
| `hotspot_sc_*` | Side-chain surface area for observed residues within sequence aggregation hotspots |
| `hotspot_sc_fraction` | Hotspot side-chain area in the assembly divided by the chain's total solvent-accessible area in that assembly |
| `solubility`, `usability` | NetSolP S and U scores. Neither estimates an absolute concentration or a yield. |
| `Tm_C` | Predicted apparent melting point in the specified thermal proteome profiling context |
| `copies`, `top1_score`, `top3` | Stoic's predicted copy number, its model score and up to three ranked oligomeric states for the isolated sequence |

ProtTimbre uses the Biopython Shrake–Rupley calculation with a 1.4 Å probe and 100 points per atom by default. Increase `--sasa-points` for a convergence check. Protein surfaces are cached by decompressed file digest and settings. The cache contains sequence and structure-derived data and belongs in local storage. The sequence score uses protpy 1.6.0 with its length-dependent window option and its terminal treatment. `residues.tsv` maps runs of five or more consecutive above-threshold residues without proline onto observed coordinates.

**Surface evidence is descriptive.** The exposed hotspot fraction combines a sequence profile with geometry. It is neither the Aggrescan3D algorithm nor a calibrated aggregation probability. A small exposed area may reflect burial in the supplied structure, missing side chains or an uncertain conformation. In membrane proteins, a hydrophobic surface can be membrane-facing. Stoichiometry specified in the coordinates does not establish the solution state.

## Group comparisons and reporting

One `properties.tsv` row represents one job and chain. `--metadata` can override `protein_class`, `host`, `growth_c`, `mode`, `target_copies` and `group`. Blank metadata cells inherit command-line defaults. Group proteins of the same class studied under a common protocol. Use separate runs for different reference scenarios when necessary.

The optional `--pareto` comparison requires a group (`--group`), `protein_class=soluble`, `host=ecoli`, a reference homomer copy number (`--target-copies`) and complete values for the comparison. If a predicted copy number differs from the reference, ProtTimbre flags the record for review. The comparison uses higher U, higher Tm and lower Na4vSS. To compare the joint geometry-based feature instead, specify `--aggregation-axis hotspot_sc_fraction`. This requires a structure and excludes partial models. Use consistent assembly contexts and compare similarly complete structures. These two comparisons answer different questions.

A protein is on the Pareto front (`front`) if no other eligible protein in its group matches or exceeds its performance on all three measures while doing strictly better on at least one. Otherwise, the protein is marked `dominated`. `review_state`, `review_structure`, `incomplete`, `no_comparator` and `out_of_scope` explain why a row did not participate. These labels describe comparisons of predicted properties. Experimental measurements are recorded separately.

`biophysics.tsv` contains one row per successful primary endpoint, plus records from `--measurements`. Provide a UTF-8 tab-delimited file with this header.

```text
job	property	evidence	value	unit	context	source	replicate
```

Use the existing job ID, a property from `solubility`, `soluble_expression`, `aggregation`, `thermal_stability` or `oligomeric_state`, and `measured` for evidence. For multiple chains identify the protein or chain in the context. Provide a finite number and unit, or a text label with `category`. Keep measurements and computed outputs in separate files. The supplied structural descriptors stay in the wide and residue tables. They do not count as extra predictions of the five primary properties.

`manifest.json` reports counts and checksums for the current result files. The input type is `paired` when a reference FASTA and coordinates are both supplied. Use a dedicated output directory for each distinct analysis. A sequence-only run refuses to reuse a directory containing `residues.tsv`, preserving the original report. Keep any shared cache separate from inputs and output tables. Exit code 0 indicates successful execution of eligible tools, 1 is invalid input or a setup error, 2 flags failed batches, and 3 indicates unmet `--require-all` coverage. Review the status columns even on a successful run.

## Prediction coverage

Each distinct job and chain contributes one opportunity per endpoint, even when multiple jobs share the same sequence. The denominator is five times the number of rows in `properties.tsv`. The numerator counts computed and cached predictions, including numeric zeros. A row is complete only when all five values are present. Coverage measures availability. Assess predictive accuracy separately against independent observations.

In `manifest.json`, `coverage.by_property` records the prediction count, the number of experimental records (including replicates) and the frequency of each model status. An experimental record never fills a missing prediction. The two NetSolP endpoints have separate entries even though they share a model invocation. The original `predictions_per_property` counts are retained. The `stats` section counts distinct model requests for computed, cached and failed results, so it can differ from row counts.

### Preview eligibility

Run `assess` with the same input arguments and `-o` as the intended assessment, adding `--dry-run`. ProtTimbre reads input files and validates the configuration schema, chain IDs and sequence mappings. It skips SASA calculations, executable and checkpoint checks, SQLite access and report generation. The counts assume an empty cache. Repeated sequences with different source temperatures or TPP modes create separate DeepSTABp requests.

A disabled predictor does not contribute any endpoints. One eligible NetSolP request contributes both S and U for every matching row. If a row is skipped with `needs_ecoli_host`, specify `--host ecoli` only when that host is appropriate. For `needs_growth_c_and_mode`, check the source growth temperature and the TPP context. Keep unknown conditions unspecified. A complete preview cannot guarantee inference success.

## Verify an archived assessment

```bash
prottimbre verify runs/demo
prottimbre verify runs/demo --json
prottimbre verify runs/demo --require-all
prottimbre verify runs/demo.zip --out runs/coverage
```

Keep `manifest.json`, `properties.tsv`, `biophysics.tsv` and, for coordinate
input, `residues.tsv` together. The source can be a directory or a ZIP
containing exactly one assessment. The ZIP may contain a surrounding folder.
The verifier reads the tables beside the manifest without extracting files.
It ignores unrelated files, including caches.

Each report file may have a `.gz` suffix. The original names in the manifest
stay unchanged. SHA-256 covers the original, uncompressed TSV bytes. A report
containing both `properties.tsv` and `properties.tsv.gz` is ambiguous and fails
verification. Keep one copy of each table.

Verification compares checksums, checks row and sequence counts, reconciles predicted values and their contexts with the evidence table, validates measured records and checks the number of observed residues per chain. It checks that auxiliary values agree with tool status, that probabilities and Stoic ranks are consistent, and that observed residue positions increase within each chain without duplicates. Gaps in partial models are allowed. It also detects a stale residue table in a sequence-only directory. For earlier manifests without `coverage`, the command derives the counts in memory and leaves the files unchanged.

Exit status 1 indicates invalid or inconsistent results. Status 2 indicates that a model failed during the original assessment. Status 3 indicates incomplete coverage when `--require-all` is requested. Otherwise the status is 0. The JSON summary goes to standard output. File agreement depends on a trusted manifest. It does not authenticate the source of the data.

### Save a coverage report

`--out` publishes all five files together in a new directory outside the source
assessment. Existing destinations are left untouched. Invalid archives produce
no report. A valid assessment with failed or missing predictions still produces
a report and retains exit status 2 or 3 when applicable.

| File | Contents |
| --- | --- |
| `index.html` | Offline report with an embedded figure, counts and any recorded tool failures |
| `coverage.svg` | Scalable figure with one status bar per property |
| `coverage.tsv` | Counts by property, including missing predictions and separate measurement counts |
| `summary.json` | The same summary printed by `--json`, including the original status names |
| `SHA256SUMS` | SHA-256 digests of the four exported files |

Each bar spans all input rows. Computed and cached values count as predictions.
Disabled and failed rows have separate columns. The `other` column groups
remaining statuses, including skipped records. Measurements include replicates
and can outnumber input rows. The export contains aggregate results and omits
individual job IDs, sequences and measurement values.

For purified samples, keep the batch identifier, assay, measurement conditions, unit and replicate identifier with the original observation. A purification usability score and a measured yield represent distinct quantities. Likewise, a thermal proteome profiling estimate and a transition temperature measured on a purified sample can describe different experimental systems. Verify comparability before pairing observations for a performance analysis.

## Does structure help?

Collect independent experimental outcomes. Keep all sequences from the same protein family in the same data split. Freeze any thresholds or fitted model on training and validation data. Compare scores on the same held-out records and preserve the assay context. A difference on a small set is uncertain. Consider resampling entire families to estimate uncertainty.

```bash
prottimbre benchmark --predictions runs/structures/properties.tsv \
  --labels aggregation.tsv --task binary --score hotspot_sc_fraction \
  --baseline Na4vSS -o runs/structures/comparison.json
```

The label file has `job`, `chain` and `label` with one prespecified outcome per job and chain. A value of 1 represents greater aggregation risk in this example. Keep only quality-controlled structures and remove redundant observations before benchmarking. The command performs no data splitting or model fitting. It reports the common set of labeled records with both scores present, exclusions, each metric and the paired difference (score minus baseline). Negative differences in error metrics favor the new score.

| Task | Metrics |
| --- | --- |
| `binary` | AUROC, average precision (stepwise PR area), prevalence. Add a prespecified `--threshold` for accuracy, balanced accuracy, sensitivity, specificity and MCC. A separate `--baseline-threshold` is supported. |
| `multiclass` | Accuracy, macro-F1 and MCC for exact class labels. For `copies` use integer strings as labels. |
| `association` | Spearman and Pearson for two continuous scales |
| `regression` | MAE, RMSE, Spearman and Pearson. Use matching physical units. |

The two identifier columns cannot serve as labels or scores. A score and its reference label cannot point to the very same column in one file. Separate tables can reuse a column name. Always verify that your labels come from independent observations. Copying predictions into another column or file defeats this check.

For binary labels the positive class is 1. By default larger scores rank first and a value at or above the threshold is positive. Set `--lower-is-positive` or `--baseline-lower-is-positive` independently to reverse ranking and use values at or below the corresponding threshold. Enter thresholds in the original units. Choose the direction before inspecting results. Sensitivity is recall for class 1, specificity is recall for class 0, and balanced accuracy is their mean.

When either score is a surface measurement or `mean_CA_pLDDT`, the benchmark checks the available `structure_status` and `assembly_status` columns. Records with a non-`ok` status are counted in `excluded.incomplete_structure`. To explore the effect of including such records, repeat with `--include-partial-structures` and inspect `n_incomplete_structures_used`. Missing scores remain excluded. Older or external tables may lack one or both status columns. In those cases the benchmark can apply only the checks supported by the supplied columns. Sequence-only comparisons do not apply structural exclusions.

### References

- [Biopython ProtParam](https://biopython.org/docs/latest/api/Bio.SeqUtils.ProtParam.html) and [Shrake–Rupley SASA](https://biopython.org/docs/latest/api/Bio.PDB.SASA.html)
- [AGGRESCAN](https://doi.org/10.1186/1471-2105-8-65) and [protpy descriptors](https://protpy.readthedocs.io/en/latest/descriptors.html)
- [Aggregation and burial in folded structures](https://doi.org/10.1093/nar/gkv359)
- [NetSolP](https://doi.org/10.1093/bioinformatics/btab801)
- [DeepSTABp](https://pmc.ncbi.nlm.nih.gov/articles/PMC10138888/)
- [Stoic](https://doi.org/10.1093/bioinformatics/btag448)
- [AlphaFold confidence interpretation](https://www.ebi.ac.uk/training/online/courses/alphafold/inputs-and-outputs/evaluating-alphafolds-predicted-structures-using-confidence-scores/plddt-understanding-local-confidence/)
