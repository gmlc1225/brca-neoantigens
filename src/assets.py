"""Cache verified inputs and stage program outputs on the destination filesystem."""

import os
import platform
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

from common import CACHE, require, sha


@contextmanager
def staged(destination):
    """Publish a file only after its writer and all checks inside the block succeed."""
    with TemporaryDirectory(prefix="stage-", dir=destination.parent) as tmp:
        candidate = Path(tmp) / destination.name
        yield candidate
        require(
            candidate.is_file() and candidate.stat().st_size > 0,
            f"No usable new output for {destination.name}",
        )
        candidate.replace(destination)


def verified_asset(path, url, expected, *, fetch=True):
    if path.exists() or path.is_symlink():
        require(
            path.is_file() and sha(path) == expected,
            f"Unexpected cached asset {path}. Move it aside and retry with the pinned archive.",
        )
        return
    require(fetch, f"Provide {path.name} or use --fetch-academic-tools after reviewing terms")
    with staged(path) as candidate:
        subprocess.run(
            ["curl", "-fsSL", "--retry", "5", "--retry-all-errors", url, "-o", str(candidate)],
            check=True,
        )
        require(sha(candidate) == expected, f"Unexpected download hash for {path.name}")


def unpack_verified(archive, destination, *, subtree=None, rebuilt=()):
    """Extract to a clean directory. Reuse an existing tree only if its inputs agree.

    Ignore locally compiled targets that the caller immediately rebuilds. Preserve user
    additions, local compiler outputs and adjacent prediction files in an existing cache.
    """
    with TemporaryDirectory(prefix="stage-", dir=destination.parent) as tmp:
        extracted = Path(tmp) / "unpacked"
        extracted.mkdir()
        if archive.suffix == ".zip":
            command = ["unzip", "-qo", str(archive), "-d", str(extracted)]
        else:
            command = ["tar", "-xjf", str(archive), "-C", str(extracted)]
        subprocess.run(command, check=True)
        tree = extracted / subtree if subtree else extracted
        require(tree.is_dir() and any(tree.iterdir()), f"Incomplete unpack of {archive.name}")
        if not (destination.exists() or destination.is_symlink()):
            tree.rename(destination)
            return
        message = (
            f"Incomplete or changed cache at {destination}. Move that directory aside "
            "and rerun this step, or use a fresh BRCA_CACHE."
        )
        require(destination.is_dir(), message)
        for source in tree.rglob("*"):
            rel = source.relative_to(tree)
            if source.name in rebuilt or rel.parts[0] == "__MACOSX":
                continue
            existing = destination / rel
            if source.is_dir():
                require(existing.is_dir(), f"{message} Missing {rel}")
            else:
                require(
                    existing.is_file()
                    and existing.stat().st_size == source.stat().st_size
                    and sha(existing) == sha(source),
                    f"{message} Check {rel}",
                )


def software_paths():
    """Select one pinned installation and let the shell wrappers use this Python."""
    require(platform.system() in ("Linux", "Darwin"), "Linux or macOS required for predictors")
    require(" " not in str(CACHE), "The upstream tools need a cache path without spaces")
    os.environ["PATH"] = str(Path(sys.executable).parent) + os.pathsep + os.getenv("PATH", "")

    def one(folder, pattern):
        found = [p for p in (CACHE / folder).glob(pattern) if p.is_dir()]
        require(
            len(found) == 1,
            f"Expected one {pattern} directory. Check BRCA_CACHE and rerun 03_resources.py",
        )
        return found[0]

    mix = one("I", "MixMHCpred-*") / "MixMHCpred"
    prime = one("PRIME", "PRIME-*") / "PRIME"
    name = "MixMHC2pred" if platform.system() == "Darwin" else "MixMHC2pred_unix"
    return mix, prime, CACHE / "II" / name
