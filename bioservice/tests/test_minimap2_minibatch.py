"""minimap2's mini-batch size (-K): passed through, validated, and without
effect on the alignments."""
import random
import shutil
import subprocess

import pytest

from tools import minimap2
from tools.minimap2 import run_minimap2


def test_the_minibatch_reaches_minimap2_and_a_bad_one_is_refused(tmp_path, monkeypatch):
    target, query = tmp_path / "t.fa", tmp_path / "q.fa"
    target.write_text(">t\nACGT\n")
    query.write_text(">q\nACGT\n")
    seen = []

    def fake_run(cmd, **_kwargs):
        seen.append(cmd)
        (tmp_path / "out.paf").touch()
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(minimap2.subprocess, "run", fake_run)
    run_minimap2(target, query, tmp_path / "out.paf", minibatch="2G")
    assert seen[-1][seen[-1].index("-K") + 1] == "2G"
    run_minimap2(target, query, tmp_path / "out.paf")
    assert "-K" not in seen[-1]
    for bad in ("0", "2T", "-K", "2G; rm", ""):
        with pytest.raises(ValueError, match="mini-batch"):
            run_minimap2(target, query, tmp_path / "out.paf", minibatch=bad)


def test_a_smaller_or_larger_minibatch_gives_the_same_alignments(tmp_path):
    if not shutil.which("minimap2"):
        pytest.skip("minimap2 not installed")
    rng = random.Random(11)
    reference = "".join(rng.choices("ACGT", k=60_000))
    target = tmp_path / "ref.fa"
    target.write_text(f">ref\n{reference}\n")
    query = tmp_path / "query.fa"
    pieces = []
    for n in range(40):
        start = rng.randrange(0, 55_000)
        piece = [c if rng.random() > 0.02 else rng.choice("ACGT") for c in reference[start:start + 4_000]]
        pieces.append(f">w{n}\n{''.join(piece)}\n")
    query.write_text("".join(pieces))
    outputs = []
    for batch in (None, "8K", "1G"):
        out = tmp_path / f"{batch}.paf"
        run_minimap2(target, query, out, preset="asm10", threads=4, eqx=True, minibatch=batch)
        outputs.append(out.read_text())
    assert outputs[0] and outputs[0] == outputs[1] == outputs[2]
