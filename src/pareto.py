"""
Pareto analysis of the decision algorithm (tasks 2 and 3).

aligned/agreements are the output of msa_scored([wt_seq, *ancestors]),
so aligned[0] is the aligned wildtype.
"""

from pathlib import Path
import pandas as pd

from .alignment_decision import find_conserved_positions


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

def _conserved_residues(tau, aligned, agreements) -> set[int]:
    """Conserved alignment columns, converted to WT residue numbers."""
    conserved = find_conserved_positions(aligned, agreements, tau)
    residues, number = set(), 0
    for column, char in enumerate(aligned[0]):
        if char != "-":
            number += 1
            if column in conserved:
                residues.add(number)
    return residues

def delta_act(df, tau, aligned, agreements, x_wt) -> float:
    """Mean activity gain of S_T,A minus that of S_T."""
    s_t = df[df["dtm"] > 0]
    s_ta = (
        s_t[
            ~s_t["position"]
            .isin(_conserved_residues(tau, aligned, agreements))
        ]
    )
    if len(s_t) == 0 or len(s_ta) == 0:
        return float("nan")
    return (s_ta["kcat_km"] - x_wt).mean() - (s_t["kcat_km"] - x_wt).mean()

def y_stat(df, tau, aligned, agreements) -> float:
    """Fraction of thermostabilizing variants surviving the filter."""
    s_t = df[df["dtm"] > 0]
    if len(s_t) == 0:
        return float("nan")
    return (
        ~s_t["position"]
        .isin(_conserved_residues(tau, aligned, agreements))
    ).mean()
