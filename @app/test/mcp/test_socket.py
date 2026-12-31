"""Verify local control before and after starting a planet in the shipping game."""

from argparse import ArgumentParser
import os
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


def verify_planet_generation_cli(binary):
    headless_environment = dict(os.environ, SDL_VIDEO_DRIVER="invalid")
    help_result = subprocess.run([binary, "--generate-planet", "--help"],
                                 capture_output=True, timeout=5, env=headless_environment)
    assert help_result.returncode == 0 and b"derivean --generate-planet" in help_result.stdout, help_result
    assert not help_result.stderr, help_result

    missing_target = subprocess.run([binary, "--generate-planet"],
                                    capture_output=True, timeout=5, env=headless_environment)
    assert missing_target.returncode == 1 and b"Specify --out" in missing_target.stderr, missing_target

    unknown_option = subprocess.run([binary, "--generate-planet", "--unknown-option"],
                                    capture_output=True, timeout=5, env=headless_environment)
    assert unknown_option.returncode == 1 and b"Unknown option" in unknown_option.stderr, unknown_option

    output = Path(__file__).resolve().parents[3] / ".out"
    with tempfile.TemporaryDirectory(dir=output) as directory:
        archive = Path(directory) / "smoke_l2.drvplanet"
        generate = subprocess.run(
            [binary, "--generate-planet", "--seed", "42", "--refinements", "2", "--step-count", "4568",
             "--target-step", "2", "--checkpoint-myr", "1", "--quiet", "--out", str(archive)],
            capture_output=True, timeout=30, env=headless_environment)
        assert generate.returncode == 0 and b"[generate-planet] Done:" in generate.stdout, generate
        assert archive.is_file(), archive

        inspect = subprocess.run(
            [binary, "--generate-planet", "--inspect", str(archive), "--verify-step", "1"],
            capture_output=True, timeout=30, env=headless_environment)
        assert inspect.returncode == 0 and b"Verified warm load: step=1" in inspect.stdout, inspect
    print("Headless --generate-planet CLI verified without SDL video initialization")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, nargs="?", default=Path(".out/app/derivean"))
    executable = parser.parse_args().executable.resolve()
    verify_incompatible_input(executable)
    verify_planet_generation_cli(executable)
    verify_local(executable)
