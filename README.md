# scaffold-hopping

**Phase 13 — Scaffold Hopping Analysis**
Track 1 — Cheminformatics Core

Given a query compound, identifies scaffold hops: structurally distinct compounds
(different Murcko scaffold) with comparable or better activity. The goal is potency
with novelty — not structural similarity.

## Scoring formula

```
hop_score = delta_pic50 - lambda * tanimoto(query, candidate)
```

A higher score = more potent AND more structurally novel relative to the query.
`--lam` (default 2.0) controls how strongly structural similarity is penalized.

## Quickstart

```bash
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt

PYTHONUTF8=1 .venv/Scripts/python main.py \
  --input data/kras_g12c_inhibitors.csv \
  --query sotorasib
```

## CLI flags

| Flag | Default | Description |
|---|---|---|
| `--input` | required | Path to compound CSV |
| `--query` | required | Query compound_name |
| `--lam` | 2.0 | Tanimoto penalty weight (lambda in hop_score) |
| `--min-delta` | -inf | Minimum pIC50 improvement required |
| `--radius` | 2 | Morgan fingerprint radius (ECFP4 = radius 2) |
| `--nbits` | 2048 | Fingerprint bit length |
| `--output-dir` | output | Output directory |

## Outputs

| File | Description |
|---|---|
| `output/scaffold_hops.csv` | Ranked hop candidates: tanimoto, pic50, delta_pic50, hop_score |
| `output/scaffold_hop_plot.png` | Tanimoto vs pIC50 scatter; query starred; ideal zone top-left |

## Notes

- Invalid or empty SMILES are skipped
- Rows without numeric `pic50` are excluded from hop scoring (but appear in plot if SMILES valid)
- Murcko scaffold comparison uses canonical SMILES string equality
- `--lam 0` ranks purely by pIC50; higher `--lam` penalizes structural similarity more
- RDKit recommended install: `conda install -c conda-forge rdkit`
