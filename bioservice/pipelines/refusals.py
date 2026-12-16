"""Refusals: an upload that cannot be compared, for a reason of its own.

Trying again cannot change the answer, and the message is written for the
person who submitted the upload. The comparison queue reports an
``UploadRefused`` as HTTP 422 (services/comparison_queue.py), and Rails shows
its message as it is and does not run the comparison again
(ReferenceComparisonPollJob). A ``ValueError`` it subclasses, so code that
already treats ValueError as the upload's fault keeps doing so.
"""
from __future__ import annotations


class UploadRefused(ValueError):
    """The upload cannot be compared; the message says why, for the submitter."""


# The comparison found nothing to align. benchmarks/accuracy.py counts a
# refusal by this opening (EUGLID_REFUSAL), so it stays at the start.
NO_ALIGNMENTS = (
    "No assembly alignments found between your genome and the selected reference: minimap2 aligned "
    "none of its sequence, so no genes could be transferred. EUGLID has no reference related closely "
    "enough to this genome, or it is not a eukaryotic nuclear genome."
)
