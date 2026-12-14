"""Verify local control before and after starting a planet in the shipping game."""

from argparse import ArgumentParser
from pathlib import Path
import subprocess
import tempfile

from verify_local_socket import verify_local


def verify_incompatible_input(binary):
    output = Path(__file__).resolve().parents[3] / ".out"
    with tempfile.TemporaryDirectory(dir=output) as directory:
        checkpoint = Path(directory) / "legacy.world"
        payload = b"legacy checkpoint fixture\0\xff"
        checkpoint.write_bytes(payload)
        timestamp = checkpoint.stat().st_mtime_ns
        for option in ("--load-checkpoint", "--save-checkpoint"):
            result = subprocess.run([binary, "--mcp", "--headless", option, checkpoint],
                                    capture_output=True, timeout=5)
            assert result.returncode == 1 and b"Incompatible checkpoint" in result.stderr, result
            assert checkpoint.read_bytes() == payload and checkpoint.stat().st_mtime_ns == timestamp
            assert list(checkpoint.parent.iterdir()) == [checkpoint]
        for options in (["--seed", "42"], ["--generation-inspector"], ["--resident-blocks", "1"]):
            result = subprocess.run([binary, "--mcp", "--headless", *options], capture_output=True, timeout=5)
            assert result.returncode == 1 and b"Usage:" in result.stderr, result
    print("Retired arguments and checkpoint paths rejected without modification")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, nargs="?", default=Path(".out/app/derivean"))
    executable = parser.parse_args().executable.resolve()
    verify_incompatible_input(executable)
    verify_local(executable)
