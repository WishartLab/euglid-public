"""Starts and follows queued Helixer predictions, each a Hugging Face Job
(services/helixer_queue.py, tools/helixer.py).

For a host where the predictions run apart from the web service
(HELIXER_WORKER=external there), started through the release link like the
comparison worker, for example:

    python <release link>/bioservice/helixer_worker.py

At most HELIXER_GPU_SLOTS Jobs run at once. Once a deploy has pointed the link
at a new release it exits as soon as every running prediction has its Job
(those Jobs go on), and its unit starts it again on the new code, which
follows them. SIGTERM exits at once; the predictions it was following are
followed again when the worker next starts.
"""
from __future__ import annotations

import logging
import os
import signal
import sys
import threading
from pathlib import Path

RELEASE = Path(__file__).resolve().parent
sys.path[0] = str(RELEASE)
os.chdir(RELEASE)

from config import settings  # noqa: E402
from pipelines import helixer_prediction  # noqa: E402
from services import helixer_queue  # noqa: E402

logging.basicConfig(
    level=logging.DEBUG if settings.bio_service_debug else logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("helixer_worker")


def main() -> None:
    settings.ensure_dirs()
    settings.export_to_env()
    release_link = Path(sys.argv[0]).absolute().parent
    if release_link == release_link.resolve():
        logger.warning("Started without the release link (%s): this worker will not restart on deploys",
                       release_link)
    stop = threading.Event()
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
    logger.info("Helixer worker starting from %s (queue %s, at most %d Hugging Face Jobs at once)",
                release_link.resolve(), helixer_queue.queue_dir(), helixer_queue.slots())
    helixer_queue.work(stop, helixer_prediction.run_prediction, release_link=release_link)


if __name__ == "__main__":
    main()
