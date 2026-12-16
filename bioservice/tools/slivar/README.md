# slivar's functions file

`slivar-functions.js` is slivar's own file, unchanged, from release v0.3.1:
<https://raw.githubusercontent.com/brentp/slivar/v0.3.1/js/slivar-functions.js>
(sha256 `6aa68e64ed798499d3f764c885aeea610ada9c1b189179084604a2d52d1c5b2b`).
`LICENSE` is slivar's (MIT) from the same tag.

The de novo gate (`tools/denovo_gate.py`) runs its `denovo()` and `x_denovo()`
with its `config` thresholds, and checks the sha256 before every run, so a
receipt naming this file names these thresholds. To move to a newer slivar,
replace both files from the new tag, update `FUNCTIONS_SHA256` in
`denovo_gate.py`, and say what changed in docs/VARIANT_PIPELINE.md.
