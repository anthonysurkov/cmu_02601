import pandas as pd

from .blast import get_homologs
from .dms import dms_in_silico, dms_best
from .final_decision import select_viable_mutations
from .iqtree import find_model
from .msa import msa_scored
from .paths import DATA_DIR
from .training_eval import evaluate_kfold, infer_tm50
from .truth import BglBRepository
from .utils import get_bglb_wt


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
    """(0) Retrieve canonical BglB sequence."""
    wt_seq = get_bglb_wt()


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
    aligned_ancestors, residue_agreement = msa_scored(
        [wt_seq, *ancestors]
    )
    conserved_positions = get_conserved_positions(
        aligned_ancestors,
        residue_agreement
    )


    """(7) Exclude mutations targeting conserved residues."""
    candidates = select_viable_mutations(
        good_mutants,
        conserved_positions
    )
    print(f"Number of viable mutations found: {len(candidates)}")


    """(8) Visualize the mutational landscape. (optional)"""
    # visualization.show_manifold(good_mutants, bad_mutants)
    # Compare thermostability scores of mutations targeting
    # conserved vs. nonconserved positions.


    """(9) Train downstream ML models on BglB single-variant mutants."""
    bglb_repo = BglBRepository(DATA_DIR / "bglb.csv")

    xgboost_models, mean_val_rmse, test_rmse = evaluate_kfold(
        bglb_repo.yield_train_val_folds()
    )


    """(10) Predict candidate TM50 values."""
    candidate_tm50s = infer_tm50(xgboost_models, candidates)
    print(candidate_tm50s)


if __name__ == "__main__":
    main()
