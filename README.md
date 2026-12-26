# ProtTimbre

**Assess protein properties from structures, sequences or both.** Use ProtTimbre on natural sequences, designed proteins or variant libraries. Each input keeps its own identifier, experimental context and per-model status. The same sequence can be evaluated once and mapped back to many designs.

[中文指南](docs/guide.zh.md) · [Worked example](examples/1crn) · [Model setup](docs/models.md) · [Output and benchmarking](docs/evaluation.md) · [DesignChord](https://github.com/TigerWindWood/DesignChord)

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

Open `runs/demo/properties.tsv`. The four artificial records contain three distinct sequences. Run the command again to verify cache hits. Replace the example FASTA with your own sequences and omit `--metadata` to start a new screen.

### Read the coverage summary

A successful run can produce only a subset of the five predictions. The [1CRN example](examples/1crn) reports **1/5 predictions** and **0/1 rows with all endpoints**. The four disabled endpoints have no values. A measured zero is a valid observation. Sequence descriptors and surface areas are reported separately.

The terminal and `manifest.json` distinguish computed values, cached values, disabled models, failed calculations and the reasons for skipped records. [Coverage definitions](docs/evaluation.md#prediction-coverage) explain the counts.

An existing results directory can be checked offline, including results from version 0.1.0. The command reads the saved tables and manifest without launching a predictor.

```bash
prottimbre verify runs/demo
```

## Start from a structure

For a folded protein, give ProtTimbre a PDB or mmCIF file. It extracts the sequence, locates aggregation hotspots and reports how much of each hotspot is exposed on the isolated chain and in the supplied assembly. Include the actual construct FASTA for a strict sequence check.

```bash
prottimbre assess --structure model.cif -o runs/model
prottimbre assess --structure complex.pdb --chain B --fasta construct.fasta -o runs/paired
prottimbre assess --structure structures/ --cache runs/shared.sqlite -o runs/library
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

Copy `examples/models.json` to `config.local.json` and point it to trusted local installations. This example describes soluble constructs evaluated for *E. coli* expression and a source organism growing at 37 °C. Choose the appropriate source temperature and assay for your data.

```bash
prottimbre doctor --config config.local.json
prottimbre assess --fasta candidates.fasta --config config.local.json \
  --protein-class soluble --host ecoli --growth-c 37 --mode Lysate \
  --target-copies 1 --group series_A --pareto --require-all \
  --cache runs/shared.sqlite -o runs/series_A
```

Use `--metadata` for mixed libraries. Membrane segments can raise sequence aggregation scores. The default workflow keeps membrane proteins in the table and excludes annotated membrane, disordered and peptide records from NetSolP. The protein class comes from your annotation.

### Interpret results

- `residues.tsv` maps sequence hotspots onto observed coordinates.
- `properties.tsv` has one row per input chain. Compare raw scores only within a relevant model, assay and construct class.
- `biophysics.tsv` stores predictions and optional experimental observations as separate, traceable records. `manifest.json` reports coverage and cache use.
- `--pareto` identifies trade-offs between higher usability, lower aggregation propensity and higher apparent melting point for a declared, comparable cohort. Solubility remains visible without receiving a second vote. A predicted state mismatch is flagged for review.
- `prottimbre benchmark` evaluates a specified endpoint against labels. Report held-out results by protein family and experimental context. The bundled labels only exercise the software.

## Test the contribution of structure

Use an independent aggregation assay to compare the sequence score with the fraction of accessible surface contributed by hotspot side chains. Both scoring methods are evaluated on the same matched records. This is an empirical check, not a claim of higher accuracy.

```bash
prottimbre benchmark --predictions runs/library/properties.tsv \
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
