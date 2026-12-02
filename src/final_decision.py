"""
(5) Final decision algorithm

Takes:
    - list[str] of thermostable predicted mutations from ML/DMS (Task 1b)
    - set[int] of strongly conserved positions from ASR (Task 4a)
Outputs:
    - list[str] of filtered, viable mutations for experimental screening
"""


from pathlib import Path
from typing import Literal

def select_viable_mutations(
<<<<<<< HEAD
    thermo_mutations: dict[int, str],
    conserved_positions: dict[int, str],
    mode: Literal["difference", "intersection", "union"] = "difference",
) -> dict[int, str]:
=======
    thermo_mutations: list[str],
    conserved_positions: set[int],
    mode: Literal["difference", "intersection"] = "difference",
) -> list[str]:
    
>>>>>>> 74df6d6 (Update final_decision)
    """
    Filters machine learning thermostable predictions against the ASR consensus.

    This function cross-references predicted mutations with strongly conserved
    ancestral positions to satisfy viable variant selection.
    """
    # Initializing final viable mutations dictionary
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

<<<<<<< HEAD
    if mode == "intersection":
       for position, mutation in thermo_mutations.items():
          if position in conserved_positions:
             viable_mutations[position] = mutation

    elif mode == "union":
       for position, residue in conserved_positions.items():
            viable_mutations[position] = residue
       for position, mutation in thermo_mutations.items():
            viable_mutations[position] = mutation

    return viable_mutations
=======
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

>>>>>>> 74df6d6 (Update final_decision)

# Testing
if __name__ == "__main__":
    test_thermo_mutations = ["M1K", "K2R", "A15V"]
    test_conserved_positions = {1, 5}

<<<<<<< HEAD
    print("Difference:", select_viable_mutations(
        test_thermo_mutations,
        test_conserved_positions)
    )
    print("Intersection:", select_viable_mutations(
        test_thermo_mutations,
        test_conserved_positions, mode="intersection")
    )
    print("Union:", select_viable_mutations(
        test_thermo_mutations,
        test_conserved_positions, mode="union")
    )
=======
    print("Difference:", select_viable_mutations(test_thermo_mutations, test_conserved_positions))
    print("Intersection:", select_viable_mutations(test_thermo_mutations, test_conserved_positions, mode="intersection"))
>>>>>>> 74df6d6 (Update final_decision)
