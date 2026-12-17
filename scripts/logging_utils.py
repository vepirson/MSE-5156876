"""Run-numbered logging: every run writes `<log_dir>/<name>_r<N>.log` (never overwriting an earlier run) and the
console. Standard library only."""

from __future__ import annotations

import logging
import re
import sys
from pathlib import Path


def next_run_path(log_dir: Path, name: str, extension: str = "log") -> Path:
    """The next unused `<log_dir>/<name>_r<N>.<extension>`, N one more than the highest existing run number."""
    log_dir.mkdir(parents=True, exist_ok=True)
    pat = re.compile(rf"^{re.escape(name)}_r(\d+)\.{re.escape(extension)}$")
    runs = [int(m.group(1)) for p in log_dir.glob(f"{name}_r*.{extension}") if (m := pat.match(p.name))]
    return log_dir / f"{name}_r{max(runs, default=0) + 1}.{extension}"


def get_logger(name: str, log_dir: Path) -> logging.Logger:
    """A logger writing to stdout and to the next `<log_dir>/<name>_r<N>.log`."""
    path = next_run_path(Path(log_dir), name)
    logger = logging.getLogger(path.stem)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    for h in (logging.FileHandler(path, mode="w", encoding="utf-8"), logging.StreamHandler(sys.stdout)):
        h.setFormatter(fmt)
        logger.addHandler(h)
    return logger
