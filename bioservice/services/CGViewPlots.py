import numpy as np
from typing import Dict, List
from tqdm import tqdm

# The lowercase bases the plots count, as the byte values held in `seq_array`.
_G = ord("g")
_C = ord("c")


def calculate_plots(sequence: str, window_size: int = None, step_size: int = None, deviation: str = "average") -> Dict:
    """
    Calculate GC-content and GC-skew plots for a sequence using NumPy, with integer positions.
    Uses dynamic window/step calculation based on genome length (optimized for eukaryotes).
    
    Args:
        sequence: The input DNA sequence (string).
        window_size: Size of the sliding window (default: auto-calculated based on genome length).
        step_size: Step size for sliding window (default: auto-calculated, typically window/10).
        deviation: Scaling mode ("average" or "scale", default: "average").
    
    Returns:
        Dictionary containing plot data for GC-content and GC-skew.
    """
    seq_len = len(sequence)
    
    # Dynamic window/step calculation (CGView approach adapted for eukaryotes)
    # For large genomes, use proportionally larger windows
    if window_size is None:
        # Target: ~10,000 data points for smooth visualization
        # window = genomeLength / 10000
        window_size = max(1000, seq_len // 10000)
    
    if step_size is None:
        # Step is typically 1/10 of window for smooth curves
        step_size = max(100, window_size // 10)
    
    print(f"Calculating plots for sequence of length {seq_len}...")
    print(f"Using window_size={window_size}bp, step_size={step_size}bp")
    print(f"Expected data points: ~{seq_len // step_size}")
    
    # One byte per base, and no intermediate Python list.
    #
    # This was `np.array(list(sequence.lower()), dtype='U1')`, which for a pig
    # chromosome 1 (~290 Mbp) builds a 290-million-element Python list before
    # numpy ever sees it — ~2.3 GB of pointers alone, on top of a 1.2 GB UCS-4
    # array and the lowercased copy of the string. Eight of those in parallel is
    # what the OOM killer kept finding.
    #
    # ASCII case folding is one bit: 'G' | 0x20 == 'g'. Only 'g'/'G' fold to
    # 0x67 and only 'c'/'C' to 0x63, so the counts below are identical to the
    # unicode comparisons they replace. `errors="replace"` keeps the array the
    # same length as the sequence (a stray non-ASCII byte becomes '?', which
    # matched neither 'g' nor 'c' before either), so window positions are
    # unchanged.
    seq_array = np.frombuffer(
        sequence.encode("ascii", errors="replace"), dtype=np.uint8
    ) | 0x20
    
    # Calculate global averages
    gc_content_avg = _calc_gc_content(seq_array)
    gc_skew_avg = _calc_gc_skew(seq_array)
    
    positions = []
    gc_content_scores = []
    gc_skew_scores = []
    
    min_gc_content, max_gc_content = 1.0, 0.0
    min_gc_skew, max_gc_skew = 1.0, 0.0
    
    half_window = window_size // 2
    
    # Sliding window calculations with progress bar
    for pos in tqdm(range(1, seq_len + 1, step_size), desc="Processing sequence", total=seq_len // step_size):
        start = max(0, pos - half_window - 1)
        stop = min(seq_len, pos + half_window)
        if stop - start < window_size:
            # Adjust window to fit the sequence at the boundaries
            if start == 0:
                stop = min(seq_len, start + window_size)
            if stop == seq_len:
                start = max(0, stop - window_size)
            # If still not enough, just use what is available
            if stop - start <= 0:
                continue
        
        window = seq_array[start:stop]
        gc_content = _calc_gc_content(window)
        gc_skew = _calc_gc_skew(window)
        
        gc_content_scores.append(gc_content)
        gc_skew_scores.append(gc_skew)
        
        min_gc_content = min(min_gc_content, gc_content)
        max_gc_content = max(max_gc_content, gc_content)
        min_gc_skew = min(min_gc_skew, gc_skew)
        max_gc_skew = max(max_gc_skew, gc_skew)
        
        # Use integer position
        positions.append(pos)
    
    # Scale scores if deviation is 'scale'
    if deviation == "scale":
        gc_content_scores = [
            _scale_value(score, {"min": gc_content_avg, "max": max_gc_content}, {"min": 0.5, "max": 1.0})
            if score >= gc_content_avg else
            _scale_value(score, {"min": min_gc_content, "max": gc_content_avg}, {"min": 0.0, "max": 0.5})
            for score in gc_content_scores
        ]
        gc_skew_scores = [
            _scale_value(score, {"min": gc_skew_avg, "max": max_gc_skew}, {"min": 0.5, "max": 1.0})
            if score >= gc_skew_avg else
            _scale_value(score, {"min": min_gc_skew, "max": gc_skew_avg}, {"min": 0.0, "max": 0.5})
            for score in gc_skew_scores
        ]
        min_gc_content, max_gc_content = 0.0, 1.0
        min_gc_skew, max_gc_skew = 0.0, 1.0
        gc_content_avg = 0.5
        gc_skew_avg = 0.5
    
    # Structure output for CGView JSON
    plots = {
        "gc-content": {
            "positions": positions,
            "scores": gc_content_scores,
            "baseline": gc_content_avg,
            "axisMin": min_gc_content,
            "axisMax": max_gc_content,
            "source": "gc-content",
            "name": "GC Content",
            "legend": "GC Content"
        },
        "gc-skew": {
            "positions": positions,
            "scores": gc_skew_scores,
            "axisMin": min_gc_skew,
            "axisMax": max_gc_skew,
            "source": "gc-skew",
            "name": "GC Skew",
            "legendPositive": "GC Skew Positive",
            "legendNegative": "GC Skew Negative",

        }
    }
    
    print(f"Calculated plots: GC-content (len={len(positions)}), GC-skew (len={len(positions)})")
    return plots

def _calc_gc_content(seq_array: np.ndarray) -> float:
    """
    Calculate GC-content for a sequence array.
    """
    if len(seq_array) == 0:
        return 0.5
    g_count = np.count_nonzero(seq_array == _G)
    c_count = np.count_nonzero(seq_array == _C)
    return (g_count + c_count) / len(seq_array)

def _calc_gc_skew(seq_array: np.ndarray) -> float:
    """
    Calculate GC-skew for a sequence array.
    """
    g_count = np.count_nonzero(seq_array == _G)
    c_count = np.count_nonzero(seq_array == _C)
    if g_count + c_count == 0:
        return 0.5
    return (g_count - c_count) / (g_count + c_count)

def _scale_value(
    value: float,
    from_range: Dict = {"min": 0.0, "max": 1.0},
    to_range: Dict = {"min": 0.0, "max": 1.0}
) -> float:
    """
    Scale a value from one range to another.
    """
    return (
        (to_range["max"] - to_range["min"])
        * (value - from_range["min"])
        / (from_range["max"] - from_range["min"])
    ) + to_range["min"]

# if __name__ == "__main__":
#     # Example usage
#     test_sequence = "ATCG" * 100000  # 400K bp test sequence
#     plots = calculate_plots(test_sequence, window_size=1000, step_size=100)
#     print("GC-content sample:", plots["gc-content"]["scores"][:5])
#     print("GC-skew sample:", plots["gc-skew"]["scores"][:5])