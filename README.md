# ProtTimbre

**ProtTimbre is a general-purpose toolkit for studying the physicochemical properties of proteins.**

Analyze a single protein or compare proteins across families and classes using amino acid sequences, 3D structures or both. From a sequence, ProtTimbre calculates properties such as molecular mass, isoelectric point, charge and hydropathy. From a structure, it reports each residue’s solvent-accessible surface area and the area buried by neighboring protein chains.

Each record retains its identifier, experimental context and the status of each calculation. When a sequence appears more than once under the same conditions, ProtTimbre reuses the sequence-based calculations.

[Worked example](examples/1crn) · [Model setup](docs/models.md) · [Verify saved reports](#verify-saved-reports) · [Output and benchmarking](docs/evaluation.md)

## Quick start

Use Python 3.10–3.12. The default run needs no GPU or model checkpoints.

```bash
git clone https://github.com/TigerWindWood/ProtTimbre.git
cd ProtTimbre
python -m venv .venv
source .venv/bin/activate
python -m pip install '.[benchmark]'
prottimbre assess --fasta examples/proteins.fasta \
  --metadata examples/metadata.tsv -o runs/demo
```

Open `runs/demo/properties.tsv`. The four example records contain three distinct sequences. Run the command again to verify cache hits. To analyze your own sequences, replace the example FASTA file and omit `--metadata` if you have no accompanying table.

### Compare sequences in one table

Use `table` for a single tab-separated file. Give each FASTA record a unique ID.
The table keeps the original order, including identical sequences with different IDs.

```bash
prottimbre table --fasta examples/proteins.fasta -o runs/comparison.tsv
```

With the [optional models](docs/models.md) configured, a single command can also
report NetSolP S and U, both DeepSTABp modes and the predicted homomer copy number.
Choose the host and source growth temperature for your sample. This example assumes
expression in *E. coli* and a source organism that grows at 25 °C.

```bash
prottimbre table --fasta proteins.fasta --config config.local.json \
  --host ecoli --growth-c 25 --mode Both --require-all -o runs/comparison-full.tsv
```

- `KR_count` and `DE_count` count Lys + Arg and Asp + Glu. Charge at the selected pH is calculated separately. The table also counts cysteine, tyrosine and tryptophan.
- `A280_1mg_mL_1cm` estimates absorbance at 280 nm for 1 mg/mL of pure protein in a 1 cm path. It divides the reduced molar extinction coefficient (M⁻¹ cm⁻¹) by the unmodified sequence mass in Da.
- S and U are model scores. Neither gives a purification success rate. The two TPP temperatures describe different assay contexts. Neither establishes the melting point of purified protein.
- Blank cells mean unavailable or unrequested results. Check `issues` for disabled tools, skipped records and failures. Zero is a valid value. A failed batch returns 2. With `--require-all`, missing predictions return 3, including either missing Tm in `Both` mode. Both cases keep the partial table.

Choose a new filename for each table. The default cache and logs are temporary.
Pass `--cache` to reuse a separate database. Use `--metadata` for per-record conditions.
Use `assess` for residue-level structure analysis, measurements, persistent logs or verifiable reports.

### Compare solubility with and without a supplied structure

Give `table` a PDB or mmCIF file, or a directory of them. ProtTimbre reads the
sequence from the first model and writes one row per file. No separate FASTA or
folding software is required. Select a single protein with `--chain A` for a
multichain file. Use `--plddt` only when the B-factor field contains pLDDT on
the 0–100 scale.

```bash
prottimbre table --structure structures/ -o runs/geometry.tsv
```

For paired scores, configure [NetSolP](docs/models.md) with `"model": "Distilled"`
and select `--host ecoli`. Add all four extra methods to include the five-model
comparison. The example below also requests both TPP modes.

```bash
prottimbre table --structure structures/ --config config.local.json \
  --solubility-config config.local.solubility.json --host ecoli \
  --growth-c 25 --mode Both --require-all -o runs/paired.tsv
```

Compare `ensemble_seq` with `ensemble_3d` and `netsolp_calibrated_seq` with
`netsolp_calibrated_3d`. The original per-model scores remain separate.
Only the paired solubility scores use coordinates. Check `structure_status`
and `issues` for missing values. Supplying only FASTA preserves the existing
sequence table. See [input checks and calibration limits](docs/paired-structures.md).

### Compare multiple solubility methods

With [local solubility models](docs/models.md#additional-solubility-columns) configured,
add `--solubility-config` to the table command. Each protein still occupies one row.

```bash
prottimbre table --fasta proteins.fasta --config config.local.json \
  --solubility-config config.local.solubility.json --host ecoli \
  --growth-c 25 --mode Both --require-all -o runs/solubility.tsv
```

The five columns report NetSolP S, ORACLE-Sol, PLM_Sol, Protein-Sol QuerySol and
the revised Wilkinson–Harrison margin. NetSolP U remains a separate expression proxy.
Compare proteins within each column. These methods use different scales and reference
systems, so averaging the raw values would be misleading.

### Check a run before loading models

Add `--dry-run` to your planned assessment. For example, preview the supplied mixed cohort with all model sections enabled.

```bash
prottimbre assess --dry-run --fasta examples/proteins.fasta \
  --metadata examples/metadata.tsv --config examples/models.json -o runs/planned
```

The preview reports 17/20 eligible predictions and lists why the other three would be skipped. It checks paired sequences and structures, groups duplicate requests and counts batches assuming an empty cache. It leaves output and cache files untouched. Add `--require-all` to return status 3 for an incomplete plan. Use `doctor` separately to check your actual installation.

### Read the coverage summary

A successful run can produce only a subset of the five predictions. The [1CRN example](examples/1crn) reports **1/5 predictions** and **0/1 rows with all endpoints**. The four disabled endpoints have no values. A measured zero is a valid observation. Sequence descriptors and surface areas are reported separately.

The terminal announces each external batch before starting it. The run manifest records elapsed seconds per tool in `stats`. The terminal and `manifest.json` distinguish computed values, cached values, disabled models, failed calculations and the reasons for skipped records. [Coverage definitions](docs/evaluation.md#prediction-coverage) explain the counts.

### Verify saved reports

Check an assessment directory or a ZIP archive offline. The verifier reads the
manifest and tables without opening a model cache or launching a predictor.
It also accepts results from version 0.1.0.

```bash
prottimbre verify runs/demo
prottimbre verify runs/demo --out runs/demo-coverage
```

Open `runs/demo-coverage/index.html` for a breakdown of computed, cached,
disabled and failed results across the five properties. The figure is also
available as `coverage.svg`. Measurements are counted separately. The report
summarizes availability and checks file consistency. It cannot establish
predictive accuracy.

Use a new output directory for each export. See the [archive guide](docs/evaluation.md#verify-an-archived-assessment)
for compression, file checksums and machine-readable output.

## Start from a structure

For a folded protein, give ProtTimbre a PDB or mmCIF file. It extracts the sequence, locates aggregation hotspots and reports how much of each hotspot is exposed on the isolated chain and in the supplied assembly. Supply a reference FASTA file to check that the sequence matches the structure.

```bash
prottimbre assess --structure model.cif -o runs/model
prottimbre assess --structure complex.pdb --chain B --fasta reference.fasta -o runs/paired
prottimbre assess --structure structures/ --cache runs/shared.sqlite -o runs/structures
```

In the [crambin example](examples/1crn), Ile25 and Cys26 lie in one sequence hotspot. Their exposed side-chain areas differ by 96.61 Å². See [coordinate mapping and limitations](docs/evaluation.md). Only use `--plddt` for structures with confidence stored in the B column.

## What gets calculated

| Endpoint | Implementation | Readout | Availability |
| --- | --- | --- | --- |
| Sequence descriptors | Biopython ProtParam | Mass, pI, charge at chosen pH, GRAVY, aromatic fraction and two extinction coefficients | Default |
| Aggregation propensity | AGGRESCAN via protpy | Normalized sequence score and hotspot counts | Default |
| Surface exposure | Gemmi and Biopython | Hydrophobic and hotspot side-chain exposure, partner burial and per-residue SASA | With coordinates |
| Solubility | NetSolP S | Solubility score for proteins expressed in *E. coli* | Local weights and `--host ecoli` |
| Soluble expression | NetSolP U | Usability for purification, an expression and solubility proxy | Same NetSolP invocation, separate weights |
| Thermal stability | DeepSTABp | Apparent TPP melting point in °C | Local model, source growth temperature and assay mode |
| Oligomeric state | Stoic | Top three homomer copy numbers and scores for each isolated chain | Local installation and model |

The basic installation calculates the first two rows and surface exposure when coordinates are supplied. The [model guide](docs/models.md) covers the three optional software environments. ProtTimbre never substitutes fabricated values for unavailable scores. Check each status column for skipped or failed predictions. No sequence is submitted to a prediction website by the orchestrator.

### Evaluate all five endpoints

Copy `examples/models.json` to `config.local.json` and point it to trusted local installations. This example assumes soluble proteins expressed in *E. coli* and a source organism that grows at 37 °C. Choose the appropriate source temperature and assay for your data.

```bash
prottimbre doctor --config config.local.json --require-all --smoke-test runs/model_check
prottimbre assess --fasta proteins.fasta --config config.local.json \
  --protein-class soluble --host ecoli --growth-c 37 --mode Lysate \
  --require-all --cache runs/shared.sqlite -o runs/proteins
prottimbre verify runs/proteins --require-all
```

The smoke test runs fresh inference for two artificial sequences and verifies the saved tables. Use a new directory for each test. Omit `--smoke-test` for a static check. A successful smoke test confirms that the selected tools run and their results can be read. Testing predictive accuracy requires independent measurements.

Use `--metadata` when protein classes or experimental conditions vary between records. Membrane segments can raise sequence aggregation scores. The default workflow keeps membrane proteins in the table and excludes annotated membrane, disordered and peptide records from NetSolP. The protein class comes from your annotation.

### Interpret results

- `residues.tsv` maps sequence hotspots onto observed coordinates.
- `properties.tsv` has one row per input chain. Compare raw scores for proteins of the same class under the same model and assay conditions.
- `biophysics.tsv` stores predictions and optional experimental observations as separate, traceable records. `manifest.json` reports coverage and cache use.
- The optional [group comparison](docs/evaluation.md#group-comparisons-and-reporting) (`--pareto`) summarizes trade-offs among purification usability, aggregation propensity and apparent melting point for proteins studied under comparable conditions.
- `prottimbre benchmark` evaluates a specified endpoint against labels. Report held-out results by protein family and experimental context. The bundled labels only exercise the software. Set `--lower-is-positive` for binary endpoints where smaller values indicate the positive class.

## Test the contribution of structure

Use an independent aggregation assay to compare the sequence score with the fraction of accessible surface contributed by hotspot side chains. Both scoring methods are evaluated on the same matched records. When comparing surface scores, the benchmark excludes records flagged for incomplete chains or assemblies by default. This is an empirical check, not a claim of higher accuracy.

```bash
prottimbre benchmark --predictions runs/structures/properties.tsv \
  --labels aggregation.tsv --task binary --score hotspot_sc_fraction \
  --baseline Na4vSS -o runs/comparison.json
```

## Reproducibility

Run `python -m unittest discover -s tests -v` after installing the benchmark extra. The tests distinguish live CPU calculations from fixture-based checks of external interfaces. Model weights and local datasets are excluded from the repository. See [evaluation notes](docs/evaluation.md) for limitations, test scope and source references.

## Citing ProtTimbre

Use **Cite this repository** on GitHub to copy the software citation in APA or BibTeX format.
The [citation metadata](CITATION.cff) identifies the package version. For work based on a
source checkout, also record the commit reported by `git rev-parse HEAD` in that checkout.

For a source archive created with `git archive` from a commit or tag, look for the
full commit ID in [`.git_archival.txt`](.git_archival.txt). A literal `$Format:%H$`
means the exporter left the revision unspecified. In that case, use the commit
from the original checkout or download record.
