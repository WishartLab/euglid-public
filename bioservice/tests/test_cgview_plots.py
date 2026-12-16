"""Coverage for the GC-content / GC-skew plot arithmetic.

The array `calculate_plots` builds used to be a Python list of one-character
strings, one per base — around 2.3 GB of pointers for a pig chromosome 1, eight
of them at once, which is what the OOM killer kept finding. It is a byte array
now. These tests pin the arithmetic that rewrite had to preserve exactly:
case-insensitive G/C counting, positions, and the boundary windows.
"""
import numpy as np
import pytest

from services.CGViewPlots import _calc_gc_content, _calc_gc_skew, calculate_plots


def _as_array(sequence):
    """The same encoding `calculate_plots` uses, for the helper-level tests."""
    return np.frombuffer(sequence.encode("ascii", errors="replace"), dtype=np.uint8) | 0x20


@pytest.mark.parametrize("sequence, expected", [
    ("GGCC", 1.0),
    ("AATT", 0.0),
    ("ACGT", 0.5),
    ("acgt", 0.5),          # soft-masked lowercase counts the same
    ("aCgT", 0.5),          # and so does a mixture
    ("ACGTNNNN", 0.25),     # N is neither
])
def test_gc_content_folds_case_and_ignores_non_gc(sequence, expected):
    assert _calc_gc_content(_as_array(sequence)) == expected


@pytest.mark.parametrize("sequence, expected", [
    ("GGGG", 1.0),
    ("CCCC", -1.0),
    ("GC", 0.0),
    ("gc", 0.0),
    ("AATT", 0.5),          # no G or C at all: the documented fallback
])
def test_gc_skew_folds_case_and_falls_back_without_gc(sequence, expected):
    assert _calc_gc_skew(_as_array(sequence)) == expected


def test_empty_sequence_gives_the_neutral_value():
    assert _calc_gc_content(_as_array("")) == 0.5


def test_iupac_and_non_ascii_do_not_shift_positions():
    """A byte that is neither g nor c must still occupy its place in the array.

    `errors="replace"` is what guarantees that: dropping unmappable bytes would
    shorten the array and slide every window after it.
    """
    assert len(_as_array("ACGTéRYKM")) == len("ACGTéRYKM")
    assert _calc_gc_content(_as_array("GCé")) == pytest.approx(2 / 3)


def test_plot_positions_and_scores_track_the_sequence():
    # Uniform sequences, so the expected score holds for any window whatever its
    # width or phase — the sliding window is actually window_size + 1 wide
    # (start = pos - half - 1, stop = pos + half), which is not this rewrite's
    # business to change.
    positions = list(range(1, 3001, 100))

    gc = calculate_plots("GGCC" * 750, window_size=300, step_size=100)["gc-content"]
    assert gc["positions"] == positions
    assert len(gc["scores"]) == len(positions)
    assert all(score == 1.0 for score in gc["scores"])
    assert (gc["axisMin"], gc["axisMax"]) == (1.0, 1.0)

    at = calculate_plots("AATT" * 750, window_size=300, step_size=100)["gc-content"]
    assert at["positions"] == positions
    assert all(score == 0.0 for score in at["scores"])


def test_case_makes_no_difference_to_a_whole_plot():
    sequence = "AAACGTTGCA" * 200
    assert calculate_plots(sequence, 300, 100) == calculate_plots(sequence.lower(), 300, 100)


def test_a_sequence_shorter_than_one_window_still_produces_a_point():
    plots = calculate_plots("ACGTTGCA", window_size=500, step_size=50)
    assert plots["gc-content"]["positions"] == [1]
    assert plots["gc-content"]["scores"] == [0.5]
