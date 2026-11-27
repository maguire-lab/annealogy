"""Shared helpers: logging, subprocess wrapper, cache keys, sequence utilities."""

import hashlib
import logging
import re
import shlex
import subprocess
import sys

logger = logging.getLogger("primersweep")


def run_cmd(cmd: list[str], check: bool = True) -> subprocess.CompletedProcess:
    logger.debug(f"Running command: {shlex.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if check and result.returncode != 0:
        logger.error(f"Error running: {shlex.join(cmd)}")
        logger.error(result.stderr)
        sys.exit(1)
    return result


def safe_name(name: str) -> str:
    """`name` with each run of characters other than letters, digits, '.' and
    '-' (spaces, slashes, brackets, ...) replaced by a single '_'."""
    return re.sub(r"[^A-Za-z0-9.-]+", "_", name).strip("_")


def cache_key(*parts) -> str:
    return hashlib.sha1("\x1f".join(map(str, parts)).encode()).hexdigest()[:12]


_COMPLEMENT = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]
