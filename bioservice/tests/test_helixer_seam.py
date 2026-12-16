"""The Helixer seam's contract, from both sides.

spec/fixtures/helixer_seam/ holds what Rails sends (queue_request.json,
merge_request.json; spec/services/bio_service_client_spec.rb builds them) and a
merge answer recorded from a real run of pipelines/helixer_merge.py on
tests/test_helixer_merge.py's upload (merge_response.json), which the Rails
specs replay. This checks that the bioservice still takes the requests and
still answers in that shape, so drift on either side fails a test.

Regenerate merge_response.json with the snippet in that file's git history
(build_upload, then helixer_merge.run) when the answer changes on purpose.
"""
import json
from pathlib import Path

import pytest

from pipelines import helixer_merge
from schemas import HelixerMergeRequest, HelixerMergeResult, HelixerSubmissionRequest
from tests.test_helixer_merge import build_upload

SEAM = Path(__file__).resolve().parents[2] / "spec" / "fixtures" / "helixer_seam"


def _read(name):
    return json.loads((SEAM / name).read_text())


@pytest.mark.parametrize("name, model", [("queue_request.json", HelixerSubmissionRequest),
                                         ("merge_request.json", HelixerMergeRequest)])
def test_the_bioservice_takes_every_field_rails_sends(name, model):
    sent = _read(name)
    assert set(sent) <= set(model.model_fields), f"Rails sends fields the bioservice ignores: {set(sent) - set(model.model_fields)}"
    model(**sent)


def test_the_recorded_merge_answer_is_a_valid_result():
    recorded = HelixerMergeResult(**_read("merge_response.json"))
    assert recorded.success and recorded.summary["added"] > 0
    assert recorded.run["format"] == "helixer-run-v1"


def test_a_merge_still_answers_as_recorded(tmp_path, monkeypatch):
    directory = build_upload(tmp_path, monkeypatch)
    fresh = helixer_merge.run(HelixerMergeRequest(job_id="job_abc", upload_dir=str(directory),
                                                  upload_fasta_path=str(directory / "genome.fasta"))).model_dump()
    recorded = _read("merge_response.json")
    assert set(fresh) == set(recorded)
    assert fresh["summary"] == recorded["summary"]
    assert fresh["artifacts"] == recorded["artifacts"]
