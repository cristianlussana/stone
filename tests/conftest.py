"""pytest temporary files go to Lustre on PPI, never /tmp.

Order: --basetemp on the command line; else $STONE_PYTEST_BASETEMP; else the klinogrid
scratch folder if it exists (PPI); else pytest's default (laptop, CI).
"""

import os
from pathlib import Path

LUSTRE_SCRATCH = Path("/lustre/storeB/project/metkl/klinogrid/tmp")


def pytest_configure(config):
    if config.option.basetemp:
        return
    env = os.environ.get("STONE_PYTEST_BASETEMP")
    if env:
        config.option.basetemp = env
    elif LUSTRE_SCRATCH.is_dir():
        config.option.basetemp = str(LUSTRE_SCRATCH / "pytest_stone")
