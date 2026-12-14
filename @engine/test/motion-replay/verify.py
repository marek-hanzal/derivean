"""Verify replay, restoration, the isolated pressure limit and six 100 s intervals."""

from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter


def verify(binary: Path) -> None:
    with TemporaryDirectory(prefix="motion-replay-", dir=binary.parent) as folder:
        for action in ("reference", "save", "resume", "limit", "long"):
            started = perf_counter()
            subprocess.run([binary, action, folder], check=True, timeout=1800)
            if action == "save":
                with (Path(folder) / "moving.planet").open("rb") as archive:
                    signature, version, graph, physics = struct.unpack("<8sIQI", archive.read(24))
                if (signature, version, physics) != (b"DeRivean", 2, 3) or graph == 0:
                    raise RuntimeError(f"Unexpected archive {signature!r} v{version}, graph {graph} v{physics}")
            print(f"S10 {action} | {perf_counter() - started:.2f} s", flush=True)


if __name__ == "__main__":
    verify(Path(sys.argv[1]).resolve(strict=True))
