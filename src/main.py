"""
Author: Anthony
Coordinates ASR-restriction pipeline.
"""

import argparse

import pandas as pd
import matplotlib.pyplot as plt
from Bio import SeqIO

from .blast import get_homologs
from .dms import dms_in_silico, dms_best
from .final_decision import select_viable_mutations
from .iqtree import find_model
from .msa import msa_scored, calculate_base_agreement
from .asr import run_asr
from .utils import get_bglb_wt
from .pareto import scan_tau, report_pareto
from .plots import plot_pareto_frontier
from .paths import DATA_DIR, REF_DIR


def main(
    regenerate_asr_model: bool = False,
    asr_model: str = "LG+I+G4",
    use_cached_homologs: bool = True
) -> None:
    """
    Coordinates ASR-restriction pipeline. Please see purpose.pdf for
    documentation of this pipeline's scientific purpose.
    """

    """(0) Retrieve canonical BglB sequence and BglB data."""
    wt_seq = get_bglb_wt()

    """(1) Perform in-silico deep mutational scanning."""
    all_mutants: pd.DataFrame = dms_in_silico()
    good_mutants: pd.DataFrame = dms_best(all_mutants)
    bad_mutants = all_mutants.loc[
        ~all_mutants.index.isin(good_mutants.index)
    ]
    print(f"Total mutants scanned: {len(all_mutants)}")
    print(f"Top-percentile mutants: {len(good_mutants)}")

    """(2) Identify BglB homologs via BLAST (or cache)."""
    if use_cached_homologs:
        bglb_homologs: list[str] = [
            str(record.seq)
            for record in SeqIO.parse(REF_DIR / "homologs.fasta", "fasta")
        ]
    else:
        bglb_homologs: list[str] = get_homologs(wt_seq)
    print(f"Number of BglB homologs found: {len(bglb_homologs)}")

    """(3) Align BglB homologs."""
    aligned_homologs, homolog_agreements = msa_scored(
        [wt_seq, *bglb_homologs]
    )

    """(4) Identify optimal amino-acid substitution model."""
    if regenerate_asr_model:
        asr_model: str = find_model(aligned_homologs)
    print(f"ASR model chosen: {asr_model}")

    """(5) Perform ancestral sequence reconstruction & score residue cons."""
    ancestors = run_asr(aligned_homologs, asr_model)
    aligned_ancestors = [aligned_homologs[0], *ancestors]
    assert aligned_homologs[0].replace("-", "") == wt_seq
    ancestral_agreements = calculate_base_agreement(aligned_ancestors)

    """(6) Evaluate pareto frontier across all values of tau."""
    asr_scan: dict[float, tuple[float, float]] = scan_tau(
        good_mutants["seq"].tolist(),
        aligned_ancestors,
        ancestral_agreements
    )
    msa_scan: dict[float, tuple[float, float]] = scan_tau( # baseline
        good_mutants["seq"].tolist(),
        aligned_homologs,
        homolog_agreements
    )
    print("ASR:")
    report_pareto(asr_scan)
    print("MSA:")
    report_pareto(msa_scan)

    """(7) Output pareto plots."""
    asr_ax = plot_pareto_frontier(asr_scan)
    msa_ax = plot_pareto_frontier(msa_scan)
    asr_ax.set_title("ASR")
    msa_ax.set_title("MSA baseline")
    xlim = (
        min(asr_ax.get_xlim()[0], msa_ax.get_xlim()[0]),
        max(asr_ax.get_xlim()[1], msa_ax.get_xlim()[1])
    )
    ylim = (
        min(asr_ax.get_ylim()[0], msa_ax.get_ylim()[0]),
        max(asr_ax.get_ylim()[1], msa_ax.get_ylim()[1])
    )
    for ax in (asr_ax, msa_ax):
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--regen-asr-model", type=bool, default=False)
    parser.add_argument("--asr-model", default="LG+I+G4")
    parser.add_argument("--use-cached-homologs", type=bool, default=True)
    args = parser.parse_args()
    main(
        args.regen_asr_model,
        args.asr_model,
        args.use_cached_homologs
    )
