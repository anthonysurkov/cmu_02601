import pandas as pd
import matplotlib.pyplot as plt

from .blast import get_homologs
from .dms import dms_in_silico, dms_best
from .final_decision import select_viable_mutations
from .iqtree import find_model
from .msa import msa_scored
from .utils import get_bglb_wt
from .pareto import scan_tau
from .plots import plot_pareto_frontier
from .paths import DATA_DIR

"""
Scientific purpose:
An alignment-based algorithm will find conserved regions across the ancestral
sequences of the target protein, which are estimated from extant homologs by
ASR.
The homologs will be identified using the BLAST algorithm with the Biopython
API wrapper. The amino-acid substitution model used by ASR will be selected
using IQ-TREE’s ModelFinder.
Our in-house algorithm will select the best candidate(s) from conserved regions
that does not propose changing the conserved regions.
The mutated protein will be evaluated with a machine learning model trained on
assay activities of single variant mutants of the protein, with features
computed by ProtBERT.
"""

def main():
    """(0) Retrieve canonical BglB sequence and BglB data."""
    wt_seq = get_bglb_wt()
    df_bglb = pd.read_csv(DATA_DIR / "bglb.csv")

    """(1) Perform in-silico deep mutational scanning."""
    all_mutants: pd.DataFrame = dms_in_silico()
    good_mutants: pd.DataFrame = dms_best(all_mutants)
    bad_mutants = all_mutants.loc[
        ~all_mutants.index.isin(good_mutants.index)
    ]
    print(f"Total mutants scanned: {len(all_mutants)}")
    print(f"Top-percentile mutants: {len(good_mutants)}")

    """(2) Identify BglB homologs via BLAST."""
    bglb_homologs: list[str] = get_homologs(wt_seq)
    print(f"Number of BglB homologs found: {len(bglb_homologs)}")

    """(3) Align BglB homologs."""
    aligned_homologs, _ = msa_scored(bglb_homologs)

    """(4) Identify optimal amino-acid substitution model."""
    asr_model: str = find_model(aligned_homologs)
    print(f"ASR model chosen: {asr_model}")

    """(5) Perform ancestral sequence reconstruction."""
    ancestors = run_asr(aligned_homologs, asr_model)

    """(6) Identify evolutionarily conserved residues."""
    aligned_ancestors, residue_agreements = msa_scored(
        [wt_seq, *ancestors]
    )

    """(7) Evaluate pareto frontier across all values of tau."""
    asr_scan: dict[float, tuple[float, float]] = scan_tau(
        df_bglb,
        good_mutants,
        aligned_ancestors,
        residue_agreements
    )
    msa_scan: dict[float, tuple[float, float]] = scan_tau( # baseline
        df_bglb,
        good_mutants,
        aligned_homologs,
        residue_agreements
    )

    """(8) Output pareto plots."""
    asr_ax = plot_pareto_frontier(asr_scan)
    msa_ax = plot_pareto_frontier(msa_scan)
    asr_ax.set_title("ASR")
    msa_ax.set_title("MSA baseline")

    plt.show()


if __name__ == "__main__":
    main()
