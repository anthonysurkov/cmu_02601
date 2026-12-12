"""Author: GPT model
"""

from math import isnan
from pathlib import Path

import pytest

from src.pareto import scan_tau


@pytest.fixture
def variants_csv(tmp_path: Path) -> Path:
    path = tmp_path / "variants.csv"
    path.write_text(
        "Variant,KM (mM),kcat (1/min),Tm (C)\n"
        "WT,2,8,50\n"
        "A1G,2,4,52\n"
        "C2T,2,12,53\n"
        "G3A,2,50,49\n"
    )
    return path


def test_scan_tau_scores_gapped_wild_type_at_thresholds(
    variants_csv: Path,
) -> None:
    results = scan_tau(
        ["A1G", "C2T", "G3A"],
        ["A-CG", "ATGG"],
        [1.0, 0.5, 0.5, 1.0],
        csv_path=variants_csv,
        num_taus=3,
    )

    assert list(results) == [0.0, 0.5, 1.0]
    shift, retention, survivors = results[0.0]
    assert isnan(shift)
    assert (retention, survivors) == (0.0, 0)

    # At tau 0.5, only position 2 survives and its efficiency is 6.
    # The two thermostable assay variants have a mean efficiency of 4.
    shift, retention, survivors = results[0.5]
    assert shift == pytest.approx(2.0)
    assert retention == pytest.approx(1 / 3)
    assert survivors == 1
    assert results[1.0] == (0.0, 1.0, 3)


def test_scan_tau_keeps_activity_shift_without_predictions(
    variants_csv: Path,
) -> None:
    results = scan_tau(
        [],
        ["ACG", "ATG"],
        [1.0, 0.5, 1.0],
        csv_path=variants_csv,
        num_taus=3,
    )

    shift, retention, survivors = results[0.5]
    assert shift == pytest.approx(2.0)
    assert isnan(retention)
    assert survivors == 0


def test_scan_tau_rejects_a_single_threshold(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="num_taus must be at least 2"):
        scan_tau(
            ["A1G"],
            ["AC"],
            [1.0, 1.0],
            csv_path=tmp_path / "unused.csv",
            num_taus=1,
        )
