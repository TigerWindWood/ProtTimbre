# Two adjacent residues, two different exposures

[Crambin (PDB 1CRN)](https://www.rcsb.org/structure/1CRN) is a 46-residue plant protein. The sequence analysis returned two aggregation-prone segments in chain A, residues 13–17 and 24–35. The adjacent residues Ile25 and Cys26 illustrate what the coordinates add to the second segment.

| Residue | Inside a sequence hotspot | Side-chain SASA at 100 points per atom | Side-chain SASA at 960 points per atom |
| --- | --- | ---: | ---: |
| Ile25 | Yes | 96.61 Å² | 98.50 Å² |
| Cys26 | Yes | 0.00 Å² | 0.00 Å² |

Ile25 has a solvent-accessible side chain in these coordinates. Cys26 has no sampled solvent-accessible side-chain area at either resolution. This identifies different exposure within the same sequence segment. It cannot establish whether either residue causes experimental aggregation.

[View the residue table](exposure.tsv) for the 100-point calculation. The table retains selected columns from `residues.tsv` and rounds areas to three decimal places. Hotspot side chains account for 25.48% of the total protein SASA at 100 points per atom and 25.77% at 960.

## Reproduce the calculation

Run these commands after installing ProtTimbre. The [coordinate snapshot](https://github.com/nglviewer/ngl/blob/0db88033650614103be761f151efc923b66e977e/data/1crn.pdb) is pinned so the atomic coordinates remain the same.

```bash
mkdir -p runs/1crn
curl -fL https://raw.githubusercontent.com/nglviewer/ngl/0db88033650614103be761f151efc923b66e977e/data/1crn.pdb -o runs/1crn/1crn.pdb
prottimbre assess --structure runs/1crn/1crn.pdb -o runs/1crn/default
prottimbre assess --structure runs/1crn/1crn.pdb --sasa-points 960 -o runs/1crn/dense
```

The example uses experimental coordinates and the default 1.4 Å solvent probe. No pLDDT interpretation or optional neural models were used. The coordinate calculation was also repeated after converting the same model to mmCIF using Gemmi 0.7.5. The default residue tables agreed across all 46 residues. This is an implementation check. Assess predictive performance with [paired experimental benchmarks](../../docs/evaluation.md).

## Check the archived results

```bash
prottimbre verify runs/1crn/default
prottimbre verify runs/1crn/dense
python examples/1crn/check_outputs.py runs/1crn
```

Each example has one predicted endpoint, zero experimental records and four disabled endpoints. Both reports should show `Prediction coverage 1/5 (partial)`. The two surface sampling resolutions correspond to the same protein and do not constitute independent biological observations.

The final command checks the coordinate digest and the published readouts using the saved reports. It compares all 46 residues across seven columns at 100 points. At 960 points it checks the residue identifiers and hotspot assignments, the two reported side-chain areas and the reported surface fraction. It requires the pinned PDB snapshot and exits with an error on disagreement.
