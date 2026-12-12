"""
Author: Anthony
Coordinates in-silico deep mutational scanning.
"""

from contextlib import closing
from hashlib import sha256
import json
import sqlite3

import pandas as pd
from tqdm import tqdm

from .paths import CACHE_DIR
from .tmprot_embeddings import MAX_LENGTH, MODEL_NAME, REPRESENTATION_LAYER
from .tmprot_handle import model_path, tmprot_predict
from .utils import mutation_to_seq, get_bglb_wt


AA_LIB = "ACDEFGHIKLMNPQRSTVWY"


# Bump this when the prediction logic changes without changing the inputs below.
CACHE_VERSION = 1
def _scan_key(bglb_wt: str) -> str:
    """Codex made this function.
    Helper function for saving DMS predictions. Generates key by which to cache.
    """
    model_digest = sha256(model_path.read_bytes()).hexdigest()
    inputs = (
        CACHE_VERSION, bglb_wt, AA_LIB, MODEL_NAME,
        REPRESENTATION_LAYER, MAX_LENGTH, model_digest,
    )
    return sha256(json.dumps(inputs).encode()).hexdigest()

def _save_prediction(
    db: sqlite3.Connection, scan_key: str, mutation: str, tm50: float
) -> float:
    """Codex made this function.
    Caches DMS prediction.
    """
    db.execute(
        "INSERT INTO predictions VALUES (?, ?, ?) "
        "ON CONFLICT (scan_key, mutation) DO NOTHING",
        (scan_key, mutation, tm50),
    )
    # Use the stored value if another run finished this prediction first.
    return db.execute(
        "SELECT tm50 FROM predictions WHERE scan_key = ? AND mutation = ?",
        (scan_key, mutation),
    ).fetchone()[0]


def dms_in_silico() -> pd.DataFrame:
    """Return WT-normalized BglB scores, resuming from saved predictions."""
    bglb_wt = get_bglb_wt()
    scan_key = _scan_key(bglb_wt)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)

    # START LLM assistance:
    cache_path = CACHE_DIR / "dms.sqlite3"
    with closing(sqlite3.connect(cache_path, isolation_level=None)) as db:
        db.execute("""
            CREATE TABLE IF NOT EXISTS predictions (
                scan_key TEXT NOT NULL,
                mutation TEXT NOT NULL,
                tm50 REAL NOT NULL,
                PRIMARY KEY (scan_key, mutation)
            )
        """)
        cached = dict(db.execute(
            "SELECT mutation, tm50 FROM predictions WHERE scan_key = ?",
            (scan_key,),
        ))
        if "wt" not in cached:
            cached["wt"] = _save_prediction(
                db,
                scan_key,
                "wt",
                tmprot_predict(bglb_wt)
            )
        wt_tm50 = cached["wt"]
        seq_tm_dict = {"wt": wt_tm50}
    # END LLM assistance

        with tqdm(
            total=len(bglb_wt) * len(AA_LIB),
            initial=len(cached) - 1,
            desc="DMS scan",
            unit="mutation",
        ) as progress:
            for i, aa_wt in enumerate(bglb_wt, start=1):
                for aa_mut in AA_LIB:
                    mut_name = f"{aa_wt}{i}{aa_mut}"
                    if mut_name in cached:
                        seq_tm_dict[mut_name] = cached[mut_name]
                        continue
                    mut_seq = mutation_to_seq(mut_name)
                    mut_tm50 = tmprot_predict(mut_seq)
                    seq_tm_dict[mut_name] = _save_prediction(
                        db, scan_key, mut_name, mut_tm50
                    )
                    progress.update()

    df = pd.DataFrame(seq_tm_dict.items(), columns=["seq", "score"])
    df["score"] = df["score"] - wt_tm50 # normalize to wt thermostability

    return df.sort_values(by="score", ascending=False)

def dms_best(
    df: pd.DataFrame,
    percentile_cutoff: float = 0.99
) -> pd.DataFrame:
    """
    Returns best (percentile_cutoff) percentile of sequence-score pairs from
    dms_in_silico.
    """
    return df[df["score"] >= df["score"].quantile(0.99)]

def get_dms_best(percentile_cutoff: float = 0.99) -> pd.DataFrame:
    df = dms_in_silico()
    return dms_best(df)
