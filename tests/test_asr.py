"""
Tests asr.py
Run in main repo: pytest tests/test_asr.py -v
*AI-generated
"""

from pathlib import Path

import pytest

from src.asr import build_tree
from src.node import Node


def test_build_tree(tmp_path: Path) -> None:
    """Test building the ancestral tree from an IQ-TREE Newick file."""

    # Write the actual IQ-TREE treefile output.
    tree_file = tmp_path / "bglb_asr.treefile"
    tree_file.write_text(
        "(protein_0:0.0000010000,"
        "(protein_1:0.0221270475,"
        "(protein_2:0.0000010000,"
        "protein_3:0.0220103998)Node3:0.0221488525"
        ")Node2:0.0000023255,"
        "(protein_4:0.0000020559,"
        "protein_5:0.0221983520)Node4:0.0224402710"
        ")Node1;"
    )

    # Provide sequences for the four ancestral nodes.
    node_dict = {
        "Node1": "AAAA",
        "Node2": "CCCC",
        "Node3": "GGGG",
        "Node4": "TTTT",
    }

    # Provide the six extant protein sequences.
    protein_seqs = [
        "ACDE",
        "FGHI",
        "KLMN",
        "PQRS",
        "TVWY",
        "AAAA",
    ]

    # Build the tree.
    result = build_tree(node_dict, protein_seqs, tmp_path)

    # Check that all six extant sequences are present.
    leaf_sequences = [
        item for item in result if isinstance(item, str)
    ]

    assert leaf_sequences == protein_seqs

    # Check that all four ancestral nodes were created.
    internal_nodes = [
        item for item in result if isinstance(item, Node)
    ]

    assert len(internal_nodes) == 4

    # Check that the root node was created.
    assert isinstance(result[-1], Node)


def test_build_tree_missing_file(tmp_path: Path) -> None:
    """Test that a missing treefile raises FileNotFoundError."""

    node_dict = {"Node1": "AAAA"}
    protein_seqs = ["ACDE"]

    with pytest.raises(FileNotFoundError):
        build_tree(node_dict, protein_seqs, tmp_path)

