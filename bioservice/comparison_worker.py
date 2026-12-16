"""Runs queued submission comparisons on the pipeline host (services/comparison_queue.py).

Started by the euglid_comparison_worker systemd unit through the release link,
for example:

    python /apps/euglid/project/euglid-rails/euglid/current/bioservice/comparison_worker.py

It exits once a deploy has pointed that link at a new release and no
comparison is running, and systemd starts it again on the new code. SIGTERM
(a stop or restart of the unit) exits at once; the comparison it was running is
queued again when the worker next starts.
"""
from __future__ import annotations

import logging
import os
import signal
import sys
import threading
from pathlib import Path

# Import from the release this worker starts in, not through the release link:
# a deploy moves the link while a comparison may still be running, and anything
# imported or read later must come from the same code.
RELEASE = Path(__file__).resolve().parent
sys.path[0] = str(RELEASE)
os.chdir(RELEASE)

from config import settings  # noqa: E402
from pipelines import comparative  # noqa: E402
from services import comparison_queue, upload_copies  # noqa: E402

logging.basicConfig(
    level=logging.DEBUG if settings.bio_service_debug else logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("comparison_worker")


def main() -> None:
    settings.ensure_dirs()
    settings.export_to_env()
    # The path this script was started by, through the release link; resolving
    # it again shows whether a deploy has moved the link since.
    release_link = Path(sys.argv[0]).absolute().parent
    if release_link == release_link.resolve():
        logger.warning("Started without the release link (%s): this worker will not restart on deploys",
                       release_link)
    stop = threading.Event()
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
    logger.info("Comparison worker starting from %s, code loaded from %s (queue %s)", release_link.resolve(),
                Path(comparative.__file__).resolve().parent.parent, comparison_queue.queue_dir())
    comparison_queue.work(stop, comparative.run_submission_comparison, release_link=release_link,
                          abandon=comparative.abandon_completeness, sweep=upload_copies.sweep)


if __name__ == "__main__":
    main()
