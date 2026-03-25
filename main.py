import sys

if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import matplotlib
matplotlib.use("Agg")

import argparse
import math
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")


# ---------------------------------------------------------------------------
# 1. Data loading
# ---------------------------------------------------------------------------

def load_compounds(path: str) -> pd.DataFrame:
    """Load compound CSV; validate SMILES; return df with mol and pic50."""
    df = pd.read_csv(path)
    required = {"compound_name", "smiles"}
    missing = required - set(df.columns)
    if missing:
        print(f"ERROR: CSV missing required columns: {missing}")
        sys.exit(1)

    n_total = len(df)

    # Ensure pic50 column exists
    if "pic50" not in df.columns:
        if "ic50_nm" in df.columns:
            ic50 = pd.to_numeric(df["ic50_nm"], errors="coerce")
            df["pic50"] = np.where(ic50 > 0, 9 - np.log10(ic50), np.nan)
        else:
            df["pic50"] = np.nan
    else:
        df["pic50"] = pd.to_numeric(df["pic50"], errors="coerce")

    # Build mol column
    def _parse(row):
        smi = str(row["smiles"]) if pd.notna(row["smiles"]) else ""
        return Chem.MolFromSmiles(smi) if smi else None

    df["mol"] = df.apply(_parse, axis=1)

    invalid = df[df["mol"].isna()]
    for _, row in invalid.iterrows():
        print(f"  [WARN] Invalid/empty SMILES for '{row['compound_name']}' — skipping")

    df = df[df["mol"].notna()].reset_index(drop=True)
    n_valid = len(df)
    print(f"Loaded {n_total} rows, {n_valid} valid, {n_total - n_valid} invalid/empty SMILES skipped.")
    return df[["compound_name", "smiles", "pic50", "mol"]]


# ---------------------------------------------------------------------------
# 2. Murcko scaffolds
# ---------------------------------------------------------------------------

def compute_murcko(df: pd.DataFrame) -> pd.DataFrame:
    """Add murcko_smiles column; acyclic compounds get 'acyclic'."""
    scaffolds = []
    for _, row in df.iterrows():
        try:
            sc = MurckoScaffold.GetScaffoldForMol(row["mol"])
            if sc is None or sc.GetNumAtoms() == 0:
                scaffolds.append("acyclic")
            else:
                scaffolds.append(Chem.MolToSmiles(sc))
        except Exception as e:
            print(f"  [WARN] Scaffold failed for '{row['compound_name']}': {e}")
            scaffolds.append("acyclic")
    df = df.copy()
    df["murcko_smiles"] = scaffolds
    return df


# ---------------------------------------------------------------------------
# 3. Morgan fingerprints
# ---------------------------------------------------------------------------

def compute_fingerprints(
    df: pd.DataFrame,
    radius: int = 2,
    nbits: int = 2048,
    chirality: bool = False,
) -> dict:
    """Return {compound_name: BitVect} using new rdFingerprintGenerator API."""
    print(f"Computing Morgan fingerprints (radius={radius}, nBits={nbits}, chirality={chirality})...")
    gen = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius, fpSize=nbits, includeChirality=chirality
    )
    return {row["compound_name"]: gen.GetFingerprint(row["mol"]) for _, row in df.iterrows()}


# ---------------------------------------------------------------------------
# 4. Tanimoto to query
# ---------------------------------------------------------------------------

def compute_tanimoto_to_query(fps: dict, query_name: str) -> pd.Series:
    """Return Series[compound_name -> tanimoto] relative to query."""
    if query_name not in fps:
        print(f"ERROR: Query '{query_name}' not found in fingerprints.")
        sys.exit(1)
    q_fp = fps[query_name]
    sims = {name: DataStructs.TanimotoSimilarity(q_fp, fp) for name, fp in fps.items()}
    return pd.Series(sims)


# ---------------------------------------------------------------------------
# 5. Scaffold hop scoring
# ---------------------------------------------------------------------------

def find_scaffold_hops(
    df: pd.DataFrame,
    query_name: str,
    tanimoto_series: pd.Series,
    lambda_penalty: float,
    min_delta: float,
) -> pd.DataFrame:
    """
    Filter and rank scaffold hops.

    hop_score = delta_pic50 - lambda_penalty * tanimoto
    """
    query_row  = df[df["compound_name"] == query_name].iloc[0]
    query_pic50  = query_row["pic50"]
    query_murcko = query_row["murcko_smiles"]

    rows = []
    for _, row in df.iterrows():
        name = row["compound_name"]
        if name == query_name:
            continue
        if row["murcko_smiles"] == query_murcko:
            continue
        if pd.isna(row["pic50"]):
            continue

        t           = tanimoto_series[name]
        delta_pic50 = float(row["pic50"]) - float(query_pic50)

        if delta_pic50 < min_delta:
            continue

        hop_score = delta_pic50 - lambda_penalty * t
        rows.append({
            "compound_name": name,
            "murcko_smiles": row["murcko_smiles"],
            "tanimoto":      round(t, 4),
            "pic50":         round(float(row["pic50"]), 3),
            "delta_pic50":   round(delta_pic50, 3),
            "hop_score":     round(hop_score, 4),
        })

    cols = ["compound_name", "murcko_smiles", "tanimoto", "pic50", "delta_pic50", "hop_score"]
    hops = pd.DataFrame(rows, columns=cols)
    if not hops.empty:
        hops = hops.sort_values(["hop_score", "pic50"], ascending=[False, False])
    return hops.reset_index(drop=True)


# ---------------------------------------------------------------------------
# 6. Plot
# ---------------------------------------------------------------------------

def plot_hop_analysis(
    df: pd.DataFrame,
    query_name: str,
    tanimoto_series: pd.Series,
    hops_df: pd.DataFrame,
    output_path: str,
) -> None:
    """Tanimoto vs pIC50 scatter; query starred; hops annotated."""
    finite_df = df[df["pic50"].notna()]
    if len(finite_df) < 2:
        print("  Skipping plot: fewer than 2 compounds with finite pIC50.")
        return

    query_pic50 = float(df.loc[df["compound_name"] == query_name, "pic50"].iloc[0])
    hop_names   = set(hops_df["compound_name"]) if not hops_df.empty else set()

    fig, ax = plt.subplots(figsize=(8, 6))

    # Non-query compounds
    for _, row in finite_df.iterrows():
        name = row["compound_name"]
        if name == query_name:
            continue
        t     = tanimoto_series[name]
        color = "#4a90d9" if name in hop_names else "#cccccc"
        ax.scatter(t, row["pic50"], color=color, s=70, zorder=3, edgecolors="#333", linewidths=0.4)
        if name in hop_names:
            ax.annotate(
                name, (t, row["pic50"]),
                textcoords="offset points", xytext=(8, 4),
                fontsize=8,
            )

    # Query — star marker
    q_t = tanimoto_series[query_name]
    ax.scatter(q_t, query_pic50, marker="*", s=280, color="crimson",
               zorder=5, label=f"Query: {query_name}", edgecolors="#333", linewidths=0.4)
    ax.annotate(
        query_name, (q_t, query_pic50),
        textcoords="offset points", xytext=(8, 4),
        fontsize=8, color="crimson", fontweight="bold",
    )

    # Reference lines
    ax.axvline(0.4, color="#888888", linestyle="--", linewidth=0.9, alpha=0.7,
               label="Tanimoto = 0.4")
    ax.axhline(query_pic50, color="crimson", linestyle="--", linewidth=0.9, alpha=0.5,
               label=f"Query pIC50 ({query_pic50:.2f})")

    # Quadrant label
    ax.text(0.02, 0.97, "Ideal hop zone\n(novel + potent)",
            transform=ax.transAxes, fontsize=7.5, color="#555555",
            va="top", ha="left", style="italic")

    ax.set_xlabel("Tanimoto Similarity to Query", fontsize=10)
    ax.set_ylabel("pIC50", fontsize=10)
    ax.set_title(f"Scaffold Hop Analysis — Query: {query_name}",
                 fontsize=11, fontweight="bold")
    ax.legend(fontsize=8, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(True, linestyle="--", alpha=0.3)

    plt.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {output_path}")


# ---------------------------------------------------------------------------
# 7. Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Scaffold Hopping Analysis",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input",      required=True,          help="Path to compound CSV")
    parser.add_argument("--query",      required=True,          help="Query compound_name")
    parser.add_argument("--lam",        type=float, default=2.0,
                        help="Lambda: Tanimoto penalty weight in hop_score")
    parser.add_argument("--min-delta",  type=float, default=float("-inf"),
                        help="Minimum delta_pic50 to include a hop")
    parser.add_argument("--radius",     type=int,   default=2,  help="Morgan FP radius")
    parser.add_argument("--nbits",      type=int,   default=2048, help="Morgan FP bit length")
    parser.add_argument("--output-dir", default="output",       help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    csv_path  = os.path.join(args.output_dir, "scaffold_hops.csv")
    plot_path = os.path.join(args.output_dir, "scaffold_hop_plot.png")

    # --- Load ---
    df = load_compounds(args.input)

    if df.empty:
        pd.DataFrame(columns=["compound_name","murcko_smiles","tanimoto",
                               "pic50","delta_pic50","hop_score"]).to_csv(csv_path, index=False)
        print("No valid compounds — exiting.")
        sys.exit(0)

    # --- Guards ---
    if args.query not in df["compound_name"].values:
        print(f"ERROR: Query '{args.query}' not found. Available: {df['compound_name'].tolist()}")
        sys.exit(1)

    query_pic50 = df.loc[df["compound_name"] == args.query, "pic50"].iloc[0]
    if pd.isna(query_pic50):
        print(f"ERROR: Query '{args.query}' has no numeric pIC50 — cannot score.")
        sys.exit(1)

    # --- Pipeline ---
    df   = compute_murcko(df)
    fps  = compute_fingerprints(df, radius=args.radius, nbits=args.nbits)
    tani = compute_tanimoto_to_query(fps, args.query)

    # Print Tanimoto values for reproducibility
    for name, t in tani.items():
        print(f"  Tanimoto({args.query}, {name}) = {t:.4f}")

    hops_df = find_scaffold_hops(df, args.query, tani, args.lam, args.min_delta)

    # Save CSV
    hops_df.to_csv(csv_path, index=False)
    print(f"\nScaffold hops ({len(hops_df)} candidates, lambda={args.lam}, min_delta={args.min_delta}):")
    if not hops_df.empty:
        print(hops_df.to_string(index=False))
    else:
        print("  (none)")
    print(f"\nSaved: {csv_path}")

    # Plot
    plot_hop_analysis(df, args.query, tani, hops_df, plot_path)
    print("\nDone.")


if __name__ == "__main__":
    main()
