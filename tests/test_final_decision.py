"""
Tests final_decision.py
Run in main repo: python -m pytest tests/test_final_decision.py -v
"""

from src.final_decision import select_viable_mutations


def test_difference_default():
    """Testing default difference mode filters out conserved positions."""

    mutations = ["M1K", "K2R", "A15V", "G120D"]
    conserved = {1, 15}

    result = select_viable_mutations(mutations, conserved)

    assert result == ["K2R", "G120D"]


def test_intersection_mode():
    """Testing intersection mode keeps only mutations at conserved positions."""

    mutations = ["M1K", "K2R", "A15V", "G120D"]
    conserved = {1, 15}

    result = select_viable_mutations(mutations, conserved, mode="intersection")

    assert result == ["M1K", "A15V"]

def test_all_conserved():
    """Testing when every proposed mutation hits a conserved position."""

    mutations = ["M1K", "A15V"]
    conserved = {1, 15}

    assert select_viable_mutations(mutations, conserved, mode="difference") == []
    assert select_viable_mutations(mutations, conserved, mode="intersection") == ["M1K", "A15V"]

def test_empty_inputs():
    """Testing edge cases with empty mutations or empty conserved positions."""
    
    assert select_viable_mutations([], {1, 5}) == []
    assert select_viable_mutations(["M1K", "K2R"], set()) == ["M1K", "K2R"]
    assert select_viable_mutations(["M1K", "K2R"], set(), mode="intersection") == []