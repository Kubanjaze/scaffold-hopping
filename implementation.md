# Phase 13 — Scaffold Hopping Analysis

**Version:** 1.1 (final as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-25
**Track:** Track 1 — Cheminformatics Core
**Tier:** Micro (2–3 hrs)
**API Cost:** $0.00 — pure RDKit + pandas + matplotlib
**Status:** ✅ Complete
**Repo:** `scaffold-hopping/` → [github](https://github.com/Kubanjaze/scaffold-hopping)

## As-Built Results (query = sotorasib, λ=2.0)

| Rank | Candidate | Tanimoto | pIC50 | ΔpIC50 | hop_score |
|---|---|---|---|---|---|
| 1 | divarasib | 0.3462 | 11.54 | +1.80 | **+1.1077** |
| 2 | adagrasib | 0.1651 | 9.20 | -0.54 | **-0.8703** |
| 3 | olomorasib | 0.2245 | 9.21 | -0.53 | **-0.9790** |

**Key insight:** Divarasib is the clear scaffold hop from sotorasib — highest potency (+1.8 log units), moderate structural similarity (Tanimoto 0.346). The CF₃-biaryl back-pocket group confirmed across phases 07, 08, and now 13 as the primary potency driver.

**With `--min-delta 0`:** Only divarasib qualifies (1 hop). adagrasib and olomorasib are less potent than sotorasib.

**Deviations from plan:**
- Used `rdFingerprintGenerator.GetMorganGenerator` (new RDKit API) instead of `AllChem.GetMorganFingerprintAsBitVect` — suppresses deprecation warning, numerically identical Tanimoto values.
- `scikit-learn` not needed — removed from requirements.txt.
- `--lam` argparse flag (not `--lambda`) — Python keyword conflict; `args.lam` access pattern confirmed safe.

---

## 1. Project Overview

### Goal

Given a query compound, identify scaffold hops: compounds with distinct Murcko
scaffolds but similar or better activity. Rank candidates by a combined score
that rewards high potency and structural novelty.

```bash
python main.py --input data/kras_g12c_inhibitors.csv --query sotorasib
```

Outputs:
- `output/scaffold_hops.csv` — ranked candidates with Tanimoto, pIC50 delta, scaffold novelty score
- `output/scaffold_hop_plot.png` — scatter: Tanimoto similarity vs pIC50, query highlighted

### What This Phase Teaches

| Concept | Detail |
|---|---|
| Scaffold hopping definition | Structurally distinct compound (different Murcko scaffold) with comparable or better activity |
| Novelty score | Penalize structural similarity: `score = pIC50_candidate - pIC50_query - λ * Tanimoto` |
| Murcko diversity filter | Only consider candidates where Murcko scaffold ≠ query scaffold |
| Tanimoto similarity | Reuse Morgan ECFP4 matrix from Phase 05 pattern |
| Activity-similarity tradeoff plot | Tanimoto on x-axis, pIC50 on y-axis — ideal hop = bottom-right (low sim, high activity) |

### Domain Context

Scaffold hopping is used when a lead scaffold hits potency/selectivity limits
and the team wants structurally novel alternatives that may have better ADMET
or IP position. The goal is NOT similarity — it IS potency with novelty.

For KRAS G12C inhibitors:
- Sotorasib vs divarasib: max Tanimoto = 0.336 (Phase 05), ΔpIC50 = +1.8 — classic hop
- Olomorasib (thienopyrimidine) is the most structurally distinct scaffold

A small 4-compound dataset tests the scaffold diversity filtering correctly. The
pipeline is designed to scale to larger libraries.

---

## 2. Architecture

```
scaffold-hopping/
├── main.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   └── kras_g12c_inhibitors.csv
└── output/
    ├── scaffold_hops.csv
    └── scaffold_hop_plot.png
```

---

## Key Concepts
- **Scaffold hopping**: Identifying structurally distinct compounds (different Murcko scaffolds) that maintain or improve biological activity relative to a query
- **Murcko scaffold diversity filter**: `MurckoScaffold.GetScaffoldForMol` extracts canonical scaffolds; only candidates with scaffolds different from the query are considered
- **Hop score formula**: `hop_score = pIC50_candidate - pIC50_query - lambda * tanimoto` balances potency gain against structural similarity
- **ECFP4 Tanimoto similarity**: Morgan fingerprints (radius=2, nBits=2048) with `rdFingerprintGenerator.GetMorganGenerator` (new RDKit API, avoids deprecation warnings)
- **Activity-similarity tradeoff**: Scatter visualization with Tanimoto on x-axis and pIC50 on y-axis highlights the ideal hop region (low similarity, high activity)

---

## 3. Scoring Formula

### Scaffold Hop Score

```
hop_score = pIC50_candidate - pIC50_query - λ * tanimoto(query, candidate)
```

- Higher score = more potent AND more structurally novel
- `λ` controls the novelty penalty (default: `λ = 2.0`)
- Only candidates where `murcko(candidate) ≠ murcko(query)` are included
- Candidates tied on score are broken by pIC50 descending

### Output columns
`compound_name, murcko_smiles, tanimoto, pic50, delta_pic50, hop_score`

---

## 4. Module Specification

### `load_compounds(path)` → pd.DataFrame
- Same pattern as Phases 05–12

### `compute_murcko(df)` → pd.DataFrame
- Add `murcko_smiles` column: `MurckoScaffold.GetScaffoldForMol` + `Chem.MolToSmiles(canonical=True)`
- Handle acyclic compounds: if scaffold is empty mol, record `"acyclic"`

### `compute_tanimoto(df, query_name)` → pd.Series
- Morgan ECFP4 fingerprints (radius=2, nBits=2048, chirality=False)
- Return Series of Tanimoto similarity to query compound, indexed by compound_name
- Exclude self-comparison (query vs query = 1.0 excluded from candidates)

### `find_scaffold_hops(df, query_name, lambda_penalty, min_pic50_delta)` → pd.DataFrame
- Filter: Murcko scaffold ≠ query Murcko scaffold
- Filter: `pic50` not NaN
- Compute hop_score per candidate
- Optional: `--min-delta` threshold (default: no minimum — show all scaffold-diverse candidates)
- Sort by hop_score descending
- Return ranked DataFrame

### `plot_hop_analysis(df, query_name, hops_df, output_path)`
- Scatter: x=Tanimoto, y=pIC50
- All compounds plotted; query highlighted (star marker, different color)
- Scaffold hops annotated with compound name
- Vertical dashed line at Tanimoto=0.4 (scaffold hop threshold convention)
- Horizontal dashed line at query pIC50 (activity reference)
- Title: f"Scaffold Hop Analysis — Query: {query_name}"
- Save at 150 dpi

### `main()`
- `--input` (required)
- `--query` (required): compound_name of the query
- `--lambda` (default: 2.0): novelty penalty weight
- `--min-delta` (default: -inf): minimum pIC50 improvement required
- `--output-dir` (default: output)
- Print: ranked hop table to stdout

---

## 5. Input CSV

Same seed CSV as Phases 05–12:
```
compound_name, smiles, ic50_nm, pic50
```

---

## 6. Verification Checklist

```bash
python main.py --input data/kras_g12c_inhibitors.csv --query sotorasib

# Expected:
# - 3 candidates (all non-query compounds with different scaffolds)
# - divarasib ranks #1 (highest pIC50 + moderate Tanimoto penalty)
# - scaffold_hops.csv: 3 rows sorted by hop_score
# - scaffold_hop_plot.png: scatter with sotorasib highlighted
```

---

## 7. Risks / Assumptions / Next Step

**Risks:**
- With only 4 compounds, all 3 non-query compounds will have distinct scaffolds (confirmed in Phase 06 — 4 unique Murcko scaffolds). The diversity filter will pass all candidates.
- `λ` default of 2.0 is a tuning parameter — different values will change ranking. Report λ in output.
- If query compound name not found in CSV, exit with clear error.

**Assumptions:**
- Higher pIC50 = more potent (standard convention)
- Murcko scaffold comparison uses canonical SMILES string equality
- No activity threshold required by default — all scaffold-diverse compounds are candidates

**Next step:** Phase 14 — Selectivity Profiling. Given activity data across multiple targets, compute selectivity index and visualize on a multi-target radar.
