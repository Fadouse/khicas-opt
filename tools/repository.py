"""Resolve the maintained source layout and flatten inputs for upstream make."""

from functools import lru_cache
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parents[1]
# Imported 2026-07-31 snapshot, also present in clones without an upstream branch.
UPSTREAM = "be61524055b8a725e8b894c2a1d46d97623d900b"


@lru_cache(maxsize=1)
def build_inputs():
    inputs = {}
    for directory in ("src", "assets", "vendor", "build"):
        for path in sorted((ROOT / directory).rglob("*")):
            # ESP-IDF owns this target's inputs; upstream CG50 make uses basenames.
            if path.is_relative_to(ROOT / "src/platform/esp32") or path.is_relative_to(ROOT / "build/esp32"):
                continue
            if "__pycache__" in path.parts or path.suffix in (".pyc", ".pyo"):
                continue
            if path.is_symlink() and not path.exists():
                raise ValueError(f"Broken build input symlink: {path}")
            if not path.is_file():
                continue
            name = "Makefile" if path.name == "Makefile.native" else path.name
            if name in inputs:
                raise ValueError(f"Duplicate build input: {name}")
            inputs[name] = path
    return inputs


def source_path(name):
    """Return a source/build input by basename, or an explicit repository path."""
    name = str(name)
    if name in build_inputs():
        return build_inputs()[name]
    return ROOT / name


def verify_pair(directory, image="khicas50.g3a", companion="khicas50.ac2", binary="khicasen.bin"):
    """Verify the exact post-link payload and companion before copying either file."""
    signature = runpy.run_path(str(ROOT / "build/stamp-part.py"))["signature"]
    data = (directory / image).read_bytes()
    part = (directory / companion).read_bytes()
    if len(data) < 0x7004 or data[32:36] != data[-4:]:
        raise ValueError(f"Invalid add-in header or trailer: {image}")
    checksum = sum(data[:32]) + sum(memoryview(data)[36:-4])
    if checksum != int.from_bytes(data[32:36], "big"):
        raise ValueError(f"Invalid add-in checksum: {image}")
    if (int.from_bytes(data[16:20], "big") ^ 0xffffffff) != len(data):
        raise ValueError(f"Add-in size mismatch: {image}")
    payload = data[0x7000:-4]
    if payload != (directory / binary).read_bytes() or payload.count(signature(part)) != 1:
        raise ValueError(f"Add-in payload and companion do not match: {image}, {companion}")
