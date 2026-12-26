# Interpreting paired solubility scores

## Supply a structure

`prottimbre table --structure sample.cif -o sample.tsv` reads the amino acid
sequence from the file. It also accepts a directory, PDB, mmCIF and gzip versions
of these formats. Use `--structures` as an alias. The program never sends
coordinates to a folding server. The original FASTA-only table stays unchanged.

- The file stem becomes the job ID. Use unique names. A directory is read in
  sorted order. Select one author chain with `--chain` if there is more than
  one protein in the first model. The chain is scored in isolation. Partners,
  ligands and additional models do not contribute to the five descriptors.
- A declared polymer sequence takes precedence. Without it, only observed residues
  can be recovered. Check for missing terminal residues, tags and modifications.
  Optionally supply `--fasta` as an exact sequence cross-check. For a batch, match
  IDs to structure stems or ID followed by `_model`. Metadata uses job and chain.
- `structure_status=ok` indicates the coordinate checks passed. A partial model
  can still have a usable declared sequence. In that case the sequence scores
  remain available and the coordinate scores stay blank. A break in a trace
  without a verified sequence or a nonstandard polymer can also block sequence
  predictions. No missing coordinates are reconstructed.
- `--plddt` reads the mean Cα confidence for a complete trace on a 0–100 scale.
  This option does not apply to crystallographic B factors. Confidence is not a
  scoring input. Low-confidence regions and different conformers can change
  surface exposure even when the mean confidence is high.
- `--dry-run` checks chain selection, sequence identity, atom coverage and
  continuity without computing surfaces or running models. Actual calculation
  additionally requires an exposed side chain. `--require-all` expects the usual
  endpoints, all configured extra scores and the requested structure pairs.
  An incomplete table returns 3. Backend failures retain exit code 2.

## Compare like with like

Use [the model configuration](models.md) with NetSolP Distilled and `--host ecoli`.
Raw NetSolP S, U and individual optional columns remain unchanged. Each pair below
uses separately fitted logistic models with and without five structure features.
For the ensemble, enable PLM_Sol, ORACLE-Sol, Protein-Sol and revised WH together.
An unavailable input leaves the affected score blank. No smaller model is
substituted for the ensemble.

| Sequence inputs | Sequence score | Score with structure |
|---|---|---|
| NetSolP-D S | `netsolp_calibrated_seq` | `netsolp_calibrated_3d` |
| All five raw scores | `ensemble_seq` | `ensemble_3d` |

These are exploratory rankings. A difference between two fitted scores does not
measure a physical change in solubility. The scores cannot establish purification
success. Neither TPP temperature nor the expression proxy U is adjusted by geometry.

## Features and calibration

The implementation uses complete standard residues and a continuous backbone.
The isolated chain excludes hydrogens and OXT. Shrake–Rupley solvent accessibility
uses a 1.4 Å probe, 192 points per atom and van der Waals radii of 1.70, 1.55,
1.52 and 1.80 Å for C, N, O and S. All atoms occlude the surface. The area
fractions use total exposed side-chain area as the denominator.

| Column | Definition |
|---|---|
| `surface_hydrophobic_fraction` | Fraction from A, V, I, L, M, F, W and Y |
| `surface_charged_fraction` | Fraction from D, E, K and R |
| `hydrophobic_patch_fraction` | Largest hydrophobic fraction within 10 Å of a Cα center with at least 5 Å² of exposed side-chain area |
| `normalized_Rg_A` | Cα radius of gyration in Å divided by the cube root of chain length |
| `nonlocal_contacts_per_residue` | Mean number of Cα neighbors within 8 Å and at least six positions apart |

The [frozen coefficients and cutoffs](../prottimbre/structure_scores.py) use
370 calibration proteins in 313 sequence groups from the
[NESG dataset](https://services.healthtech.dtu.dk/services/NetSolP-1.0/data/NESG_testset.csv).
Each fit standardizes inputs and uses L2 logistic regression with C = 0.1.
Five grouped out-of-fold predictions set a separate cutoff for each model
targeting at least 80% calibration recall. All 370 proteins then contribute to
the final fits. Inference requires neither training data nor scikit-learn.

In a retrospective test of 816 other NESG proteins with ESMFold v1 monomers
(one additional recycle), the five-model pair changed false positives from
131 to 115, false negatives from 100 to 113 and accuracy from 71.69% to 72.06%.
The paired 95% interval for the accuracy change included zero. Fewer false
positives came with lower recall. Known upstream data overlap, different
structure sources and atypical proteins limit generalization. Use independent
measurements for new targets and conditions.
