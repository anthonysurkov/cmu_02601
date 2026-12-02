"""
(4a) Alignment decision algorithm

Takes:
    - list[str] of aligned sequences
    - list[float] of agreement between residues across aligned sequences
Outputs:
    -dict[int, str] of all positions strongly conserved in ASR (residue agreement
    within some parameter theta)
"""

from pathlib import Path


# Default theta is variable (we can change later)
DEFAULT_TAU = 0.7
GAP = "-"


def _get_amino_residue(
    protein_strings: list[str],
    string_index: int
) -> tuple[str | None, float]:
    """
    Searches for the most frequent amino acid at a specific alignment location.

    This helper function takes a number of sequences at a particular length, and
    builds a frequency map (dictionary) and returns the residue with the highest
    count
    """
    temp_dict: dict[str, int] = {}
    max_count = 0

    # Counting residue frequencies at position string_index across all proteins
    for protein in protein_strings:
        residue = protein[string_index]
        temp_dict[residue] = temp_dict.get(residue, 0) + 1

    # Finding residue with highest count
    for key, value in temp_dict.items():
        if value > max_count:
            max_count = value
            most_common_residue = key

    agreement = max_count / len(protein_strings)

    if most_common_residue == GAP:
        return None, agreement
    else:
        return most_common_residue, agreement

def find_conserved_positions(
    protein_strings: list[str],
    tau: float = DEFAULT_TAU
) -> dict[int, str]:
    """
    Searching for alignment positions that are strictly above theta.

    This function find_conserved_positions iterates through agreement scores
    (from part 4) and compares with the residues the proteins.
    """
    # Initializing final common residues dictionary
    common_residues: dict[int, str] = {}

    # Checking agreement scores against theta
    for index in range(len(protein_strings[0])):
        winner_residue, agreement = _get_amino_residue(protein_strings, index)
        if winner_residue is not None and agreement > tau:
            common_residues[index] = winner_residue
    return common_residues  

if __name__ == "__main__":
    # Quick testing
    # Took first 8 aminos of Ecoli Bglb (first)
    protein_strings = ["MKTKFPKD","MKT-FPKD","MK--FPKD","MKA-FPRD"]

    conserved_pos = find_conserved_positions(protein_strings)
    print(conserved_pos)
