"""Author: Vaishnavi Venuturimilli
(5) Final decision algorithm

Cross-references ML/DMS thermostability predictions with strongly conserved
ASR positions to select viable variants.
"""


from pathlib import Path
from typing import Literal

def select_viable_mutations(
    thermo_mutations: list[str],
    conserved_positions: set[int],
    mode: Literal["difference", "intersection"] = "difference",
) -> list[str]:
    """
    Filters machine learning thermostable predictions against the ASR consensus.

    This function cross-references predicted mutations with strongly conserved
    ancestral positions to satisfy viable variant selection.

    Takes:
    - list[str] of thermostable predicted mutations from ML/DMS (Task 1b)
    - set[int] of strongly conserved positions from ASR (Task 4a)

    Outputs:
    - list[str] of filtered, viable mutations for experimental screening
    """

    # Initializing final viable mutations list
    viable_mutations: list[str] = []

    if mode == "difference":
    # Keeps only the proposed mutations that do not hit a conserved position.
    # This is the main pipeline filter—we avoid mutating evolutionarily-
    # conserved residues so we don't break the enzyme's core function.
    # Set difference between thermostable mutations proposed by ML/DMS and ASR
        for mutant in thermo_mutations:
            position = int(mutant[1:-1])
            if position not in conserved_positions:
                viable_mutations.append(mutant)

    elif  mode == "intersection":
        # Optionally
        # Keeps only the proposed mutations that do hit a conserved position.
        # comparing predicted thermostability scores of mutations at conserved
        # vs. non-conserved sites
        for mutant in thermo_mutations:
            position = int(mutant[1:-1])
            if position in conserved_positions:
                viable_mutations.append(mutant)

    return viable_mutations

# Testing
if __name__ == "__main__":
    test_thermo_mutations = ["M1K", "K2R", "A15V"]
    test_conserved_positions = {1, 5}

    print(
        "Difference:",
        select_viable_mutations(
            test_thermo_mutations,
            test_conserved_positions
        )
    )
    print(
        "Intersection:",
        select_viable_mutations(
            test_thermo_mutations,
            test_conserved_positions,
            mode="intersection"
        )
    )
