"""Author: Vaishnavi Venuturimilli
(4a) Alignment decision algorithm

Identifies strongly conserved alignment positions from ancestral sequence
reconstruction (ASR) column-wise agreement scores.
"""

from pathlib import Path


# Default tau is variable (can be changed)
DEFAULT_TAU = 0.7

def find_conserved_positions(
    agreements: list[float],
    tau: float = DEFAULT_TAU
) -> set[int]:
    
    """
    Returns the set of alignment indices where agreement is strictly over tau.

    Arguments:
        agreements: list[float] of agreements between residues across aligned
        sequences in [0.0, 1.0], ordered by 0-based alignment position.
        tau: Conservation threshold in [0.0, 1.0]. Positions with agreement
            strictly greater than tau are treated as conserved

    Outputs:
        set[int] of all 0-based alignment indices where agreement > tau.
    """

    conserved_positions: set[int] = set()

    for index, value in enumerate(agreements):
        if value > tau:
            conserved_positions.add(index)

    return conserved_positions



if __name__ == "__main__":
    # Testing 
    agreements = [1.0, 0.9, 0.65, 0.4, 0.85, 0.5, 0.95, 0.8]
    print(find_conserved_positions(agreements))

