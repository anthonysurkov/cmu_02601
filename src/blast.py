from pathlib import Path

from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

from .paths import DATA_DIR, CACHE_DIR
from .utils import read_fasta


<<<<<<< HEAD
BLAST_PROGRAM = "blastp" #  protein against protein
BLAST_DATABASE = "swissprot"  # chosen dataset which is one half of uniprot
MAX_HITS = 250  # blast query over database for BgIB homologs retreives 250 hits
E_VALUE_CUTOFF = 1e-10  # strict setting to only get the good matches
MIN_IDENTITY = 0.35 # a hit must match your BglB at 35% of aligned positions
=======
BLAST_PROGRAM = "blastp" #protein against protein 
BLAST_DATABASE = "swissprot"  #chosen dataset which is one half of uniprot 
MAX_HITS = 250  # blast query over database for BgIB homologs retreives 250 hits 
E_VALUE_CUTOFF = 1e-10  # strict setting to only get the good matches 
MIN_IDENTITY = 0.90 # a hit must match your BglB at 90% of aligned positions 
CACHE_DIR = DATA_DIR / "blast" 
>>>>>>> 7c3ffed (backup helper functions)


def _get_cache_path(sequence: str) -> Path:
    """Creating filename with residues and sequence lengths."""
    tag = f"{len(sequence)}_{sequence[:10]}"
    return CACHE_DIR / f"blast_{tag}.xml"

def _run_blast(sequence: str, cache_path: Path) -> None:
    """Retrieves blast results from NCBI and caches them locally."""
    result_handle = NCBIWWW.qblast(
        program=BLAST_PROGRAM,
        database=BLAST_DATABASE,
        sequence=sequence,
        hitlist_size=MAX_HITS,
        expect=E_VALUE_CUTOFF,
    )
    cache_path.parent.mkdir(parents=True, exist_ok=True) #makes directory
    cache_path.write_text(result_handle.read()) #writes string and then closes it
    result_handle.close()

def _get_identity(hsp, alignment_length: int) -> float:
    """
    Gets percent identity for one alignment. `hsp` is a BLAST object showing
    one aligned region between the query and the SwissProt database.
    (High-scoring segment pair).
    hsp.identities is the number of positions in the alignment representing the
    same amino acid across both sequences.
    """
    if alignment_length == 0:
        return 0.0
    return hsp.identities / alignment_length

def _parse_blast(cache_path: Path) -> list[str]:
    """Converts .XML into a list of sequences."""
    sequences = []  # grows to at most MAX_HITS

    with open(cache_path) as xml_file: #loading the file
        record = NCBIXML.read(xml_file)

    for alignment in record.alignments:  # up to 250 alignments
        hsp = alignment.hsps[0]  # best scoring local alignment only, blast lists best first
        identity = _get_identity(hsp, hsp.align_length) 

        if hsp.expect > E_VALUE_CUTOFF or identity < MIN_IDENTITY: #filter
            continue

        # gaps are an artifact of the pairwise alignment in module 4
        # realigns everything, so store the plain hit sequence.
        sequences.append(hsp.sbjct.replace("-", "")) 

    return sequences

def get_homologs(sequence: str, use_cache: bool = True) -> list[str]:
    """
    Given a reference BglB sequence, returns that sequence plus all of its
    BLAST homologs. Only queries NCBI if cache does not exist.
    """
    cache_path = _get_cache_path(sequence)

    if not (cache_path.exists()):
        _run_blast(sequence, cache_path)

    homologs = _parse_blast(cache_path)
    print(f"kept {len(homologs)} hits out of {MAX_HITS}.")

    return [sequence] + homologs

if __name__ == "__main__":
    canonical = read_fasta(DATA_DIR / "bglb_canonical.fasta") #reading ref file
    print(f"Query length: {len(canonical)} residues") # checking to make sure
    # residues are around 400-500

    results = get_homologs(canonical)
    print(f"Total sequences for ASR: {len(results)}") #running full pipeline
    # and getting final count
