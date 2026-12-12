#Anthony + Gauri
"""
Authors: Gauri, Anthony
Pareto analysis of the decision algorithm (tasks 2 and 3).

aligned/agreements are the output of msa_scored([wt_seq, *ancestors]),
so aligned[0] is the aligned wildtype.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm

from .paths import DATA_DIR, REF_DIR


def load_variants(csv_path: Path) -> tuple[pd.DataFrame, float]:
    """Reads bglb.csv into one row per mutant; also returns x_WT."""
    df = pd.read_csv(csv_path).rename(columns={
        "KM (mM)": "km", "kcat (1/min)": "kcat", "Tm (C)": "tm"
    })
    df = df.dropna(subset=["km", "kcat", "tm"])
    df = df.groupby("Variant", as_index=False)[["km", "kcat", "tm"]].mean()
    df["kcat_km"] = df["kcat"] / df["km"]

    wt = df[df["Variant"] == "WT"].iloc[0]
    mut = df[df["Variant"] != "WT"].copy()
    mut["position"] = mut["Variant"].str[1:-1].astype(int)
    mut["dtm"] = mut["tm"] - wt["tm"]

    # migrate to different fxn later or put under verbose tag
    s_t = mut.loc[mut["dtm"] > 0]
    baseline = s_t["kcat_km"].mean()
    print(f"Baseline activity: {baseline:.4f}")

    return mut, float(wt["kcat_km"])

def _conserved_residues(
    tau: float,
    aligned: list[str],
    agreements: list[float]
) -> set[int]:
    """Conserved alignment columns, converted to WT residue numbers."""
    residues, number = set(), 0
    for char, agreement in zip(aligned[0], agreements, strict=True):
        if char != "-":
            number += 1
            if agreement > tau:
                residues.add(number)
    return residues

def delta_act(
    df: pd.DataFrame,
    conserved_positions: set[int],
    *,
    epsilon: float = 0.0
) -> float:
    """Activity enrichment among retained thermostability enhancers."""
    s_t = df.loc[df["dtm"] > epsilon].dropna(subset=["kcat_km"])
    s_selected_t = s_t.loc[
        ~s_t["position"].isin(conserved_positions)
    ]

    if s_t.empty or s_selected_t.empty:
        return float("nan")

    return (
        s_selected_t["kcat_km"].mean()
        - s_t["kcat_km"].mean()
    )

def y_stat(
    theoretical_mutants: list[str] | None,
    conserved_positions: set[int]
) -> float:
    """Fraction of predicted thermostability enhancers retained."""
    retention, _ = _retention_stats(theoretical_mutants, conserved_positions)
    return retention

def _retention_stats(
    theoretical_mutants: list[str] | None,
    conserved_positions: set[int]
) -> tuple[float, int]:
    """Fraction and count of predicted thermostability enhancers retained."""
    if theoretical_mutants is None or len(theoretical_mutants) == 0:
        return float("nan"), 0

    retained_count = sum(
        int(mut[1:-1]) not in conserved_positions
        for mut in theoretical_mutants
    )
    return retained_count / len(theoretical_mutants), retained_count

def report_pareto(
    scan: dict[float, tuple[float, float, int]]
) -> None:
    points = [
        (tau, d, r, retained_count)
        for tau, (d, r, retained_count) in scan.items()
        if np.isfinite(d) and np.isfinite(r)
    ]
    frontier = [
        (tau, d, r, retained_count)
        for tau, d, r, retained_count in points
        if not any(
            d2 >= d and r2 >= r and (d2 > d or r2 > r)
            for _, d2, r2, _ in points
        )
    ]

    print(
        f"{'Tau':>8} {'Activity shift':>16} {'Retention':>12} {'Survivors':>9}"
    )
    for tau, d, r, retained_count in sorted(
        frontier, key=lambda p: p[2], reverse=True
    ):
        print(f"{tau:8.4f} {d:16.4f} {r:12.2%} {retained_count:9d}")

def scan_tau(
    theoretical_mutants: list[str] | None,
    aligned: list[str],
    agreements: list[float],
    *,
    csv_path: Path = DATA_DIR / "bglb.csv",
    num_taus: int = 100,
    epsilon: float = 0.0
) -> dict[float, tuple[float, float, int]]:
    """Return activity shift, retention fraction, and survivor count by tau."""
    if num_taus < 2:
        raise ValueError("num_taus must be at least 2")

    df, _ = load_variants(csv_path)

    results = {}

    for tau in tqdm(np.linspace(0, 1, num=num_taus)):
        conserved_positions = _conserved_residues(
            tau, aligned, agreements
        )

        d = delta_act(df, conserved_positions, epsilon=epsilon)
        y, retained_count = _retention_stats(
            theoretical_mutants, conserved_positions
        )

        results[float(tau)] = (d, y, retained_count)

    return results
