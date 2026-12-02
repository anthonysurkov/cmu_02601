"""
Pareto analysis of the decision algorithm (tasks 2 and 3).

aligned/agreements are the output of msa_scored([wt_seq, *ancestors]),
so aligned[0] is the aligned wildtype.
"""

from pathlib import Path

import numpy as np
import pandas as pd


def load_variants(csv_path: Path) -> tuple[pd.DataFrame, float]:
    """Reads bglb.csv into one row per mutant; also returns x_WT."""
    df = pd.read_csv(csv_path).rename(columns={
        "KM (mM)": "km", "kcat (1/min)": "kcat", "Tm (C)": "tm"})
    df = df.dropna(subset=["km", "kcat", "tm"])
    df = df.groupby("Variant", as_index=False)[["km", "kcat", "tm"]].mean()
    df["kcat_km"] = df["kcat"] / df["km"]

    wt = df[df["Variant"] == "WT"].iloc[0]
    mut = df[df["Variant"] != "WT"].copy()
    mut["position"] = mut["Variant"].str[1:-1].astype(int)
    mut["dtm"] = mut["tm"] - wt["tm"]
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
    theoretical_mutants: list[str],
    conserved_positions: set[int]
) -> float:
    """Fraction of predicted thermostability enhancers retained."""
    if not theoretical_mutants:
        return float("nan")

    return sum(
        int(mut[1:-1]) not in conserved_positions
        for mut in theoretical_mutants
    ) / len(theoretical_mutants)

def scan_tau(
    df: pd.DataFrame,
    theoretical_mutants: list[str],
    aligned: list[str],
    agreements: list[float],
    *,
    num_taus: int = 100,
    epsilon: float = 0.0
) -> dict[float, tuple[float, float]]:
    """Evaluate activity enrichment and retention across tau in [0, 1]."""
    if num_taus < 2:
        raise ValueError("num_taus must be at least 2")

    results = {}

    for tau in np.linspace(0, 1, num=num_taus):
        conserved_positions = _conserved_residues(
            tau, aligned, agreements
        )

        d = delta_act(df, conserved_positions, epsilon=epsilon)
        y = y_stat(theoretical_mutants, conserved_positions)

        results[float(tau)] = (d, y)

    return results
