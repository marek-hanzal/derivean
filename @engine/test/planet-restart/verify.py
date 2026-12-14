"""Run independent reference, writer and reader processes against isolated checkpoints."""

import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter


def run(binary: Path, scenario: str, action: str, directory: Path, *arguments: object) -> None:
    command = [str(binary), scenario, action, str(directory), *map(str, arguments)]
    subprocess.run(command, check=True, timeout=600)


def verify_mixing_argument(binary: Path, directory: Path) -> None:
    result = subprocess.run(
        [str(binary), "planet", "reference", str(directory), "0", "42", "", "unexpected"],
        capture_output=True,
        text=True,
        timeout=30,
    )
    if result.returncode == 0 or "mixing must be seeded or quiet" not in result.stderr:
        raise RuntimeError(f"Unknown mixing mode was not rejected by the native runner: {result.stderr}")


def verify_affine(binary: Path, directory: Path) -> None:
    for action in ("reference", "save", "resume"):
        run(binary, "affine", action, directory)
    print("S09g affine | v2, fresh process, reverse visits and order, further refinement and balance PASS", flush=True)


def verify_events(binary: Path, directory: Path) -> None:
    for event, checkpoints in (
        ("fixed", ("fixed-5",)),
        ("return", ("return-deep-4", "return-day-4", "return-day-5", "return-idle-5")),
    ):
        for action in ("reference", "save"):
            run(binary, "event", action, directory, event, "")
        for checkpoint in checkpoints:
            run(binary, "event", "resume", directory, event, checkpoint)
        print(f"S09a {event} | production archive, fresh process and future balance PASS", flush=True)


def verify_planet(binary: Path, directory: Path, refinement: int, seed: int, mixing: str) -> None:
    start = perf_counter()
    run(binary, "planet", "reference", directory, refinement, seed, "", mixing)
    checkpoints = ["deep-0", "deep-5", "deep-16", "day-0"]
    if refinement == 0 and seed == 42:
        checkpoints += ["day-37", "changed-seed"]
    for checkpoint in checkpoints:
        if checkpoint != "changed-seed":
            run(binary, "planet", "save", directory, refinement, seed, checkpoint, mixing)
        run(binary, "planet", "resume", directory, refinement, seed, checkpoint, mixing)
    print(
        f"S09g seed {seed}, refinement {refinement}, {mixing} | {len(checkpoints)} fresh reloads "
        f"and independent field comparisons PASS | {perf_counter() - start:.2f} s",
        flush=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    scenarios = parser.add_mutually_exclusive_group()
    scenarios.add_argument("--events-only", action="store_true")
    scenarios.add_argument("--affine-only", action="store_true")
    parser.add_argument("--seed", type=int, choices=(42, 43), action="append")
    parser.add_argument("--refinement", type=int, choices=(0, 1, 2), action="append")
    parser.add_argument("--mixing", choices=("seeded", "quiet"), action="append")
    arguments = parser.parse_args()
    binary = arguments.binary.resolve(strict=True)
    subprocess.run([str(binary), "clock-oracle"], check=True, timeout=600)
    with TemporaryDirectory(prefix="planet-restart-", dir=binary.parent) as output:
        directory = Path(output)
        verify_mixing_argument(binary, directory)
        if not arguments.affine_only:
            verify_events(binary, directory)
        if not arguments.events_only:
            verify_affine(binary, directory)
        if not arguments.events_only and not arguments.affine_only:
            for refinement in arguments.refinement or (0, 1, 2):
                for seed in arguments.seed or (42, 43):
                    modes = arguments.mixing or (("seeded", "quiet") if (refinement, seed) == (1, 43) else ("seeded",))
                    for mixing in modes:
                        with TemporaryDirectory(dir=directory) as world:
                            verify_planet(binary, Path(world), refinement, seed, mixing)


if __name__ == "__main__":
    main()
