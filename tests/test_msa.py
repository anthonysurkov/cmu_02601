"""Author: GPT model
"""

import pytest

from src.msa import calculate_base_agreement, msa_scored


def test_msa_scored_aligns_offset_sequences() -> None:
    sequences = ["CGT", "ACGT", "CGTA"]

    aligned, scores = msa_scored(sequences)

    assert aligned == ["-CGT-", "ACGT-", "-CGTA"]
    assert scores == pytest.approx([1 / 3, 1.0, 1.0, 1.0, 1 / 3])


def test_msa_scored_preserves_identical_sequences() -> None:
    sequences = ["ACGT", "ACGT"]

    aligned, scores = msa_scored(sequences)

    assert aligned == sequences
    assert scores == [1.0, 1.0, 1.0, 1.0]


def test_msa_scored_rejects_disjoint_sequences() -> None:
    with pytest.raises(ValueError, match="Cannot align sequences 0 and 1"):
        msa_scored(["AC", "GT"])


def test_calculate_base_agreement_scores_gapped_columns() -> None:
    aligned = ["ACA", "ATA", "A-A", "A-G", "A-G"]

    assert calculate_base_agreement(aligned) == pytest.approx([1, 1 / 5, 3 / 5])


def test_calculate_base_agreement_accepts_empty_input() -> None:
    assert calculate_base_agreement([]) == []


def test_calculate_base_agreement_rejects_unequal_lengths() -> None:
    with pytest.raises(
        ValueError, match="Aligned sequences must have equal lengths"
    ):
        calculate_base_agreement(["AC", "A"])
