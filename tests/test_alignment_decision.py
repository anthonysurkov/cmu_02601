"""
Tests alignment_decision.py
Run in main repo: python -m pytest tests/test_alignment_decision.py -v
"""

from src.alignment_decision import find_conserved_positions

def test_default_tau():
    """Testing to check basic filtering with the default tau (0.7)."""

    agreements = [1.0, 0.9, 0.65, 0.4, 0.85, 0.5, 0.95, 0.8]
    result = find_conserved_positions(agreements)

    assert result == {0, 1, 4, 6, 7}

def test_greater_than_tau():
    """Testing that values equal to tau are excluded."""

    agreements = [0.7, 0.71, 0.69]
    result = find_conserved_positions(agreements, tau=0.7)

    assert result == {1}

def test_custom_tau():
    """Testing to check that passing a custom tau changes the threshold."""
    agreements = [0.2, 0.5, 0.8, 0.95]

    assert find_conserved_positions(agreements, tau=0.4) == {1, 2, 3}
    assert find_conserved_positions(agreements, tau=0.9) == {3}

def test_empty_matches():
    """Testing the edge cases - empty input and no positions above tau."""
    
    assert find_conserved_positions([]) == set()
    assert find_conserved_positions([0.1, 0.3, 0.5], tau=0.7) == set()