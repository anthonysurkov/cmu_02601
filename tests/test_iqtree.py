"""
Tests iqtree.py
Run in main repo: pytest tests/test_iqtree.py -v
"""

from src.iqtree import find_model

def test_model_finder_simple(tmp_path):
    """Test to check whether a non empty string was returned"""

    # Provide 4 distinct sequences 
    sequences = ["MKFPKDFMWGTATAAYQIEGA", "MKFPEDFLWGTATAAYQIEGA",
                  "MRFPKDFMWGAATAAYQVEGA", "MRFPEDFLWGAATAAYQVEGS"]

    model = find_model(sequences, workdir=tmp_path)

    assert isinstance(model, str)
    # Checking that a non empty string was returned
    assert len(model) > 0

def test_find_model_files(tmp_path):
    """Test to check if expected files were created"""

    # Provide 4 distinct sequences 
    sequences = ["MKFPKDFMWGTATAAYQIEGA", "MKFPEDFLWGTATAAYQIEGA",
                      "MRFPKDFMWGAATAAYQVEGA", "MRFPEDFLWGAATAAYQVEGS"]

    find_model(sequences, workdir=tmp_path)

    # Testing if expected files were created
    assert (tmp_path / "homologs.fasta").exists()
    assert (tmp_path / "aligned.fasta").exists()
    assert (tmp_path / "run.iqtree").exists()
    