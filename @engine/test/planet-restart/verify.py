"""Run independent reference, writer and reader processes against isolated checkpoints."""

import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter


def run(binary: Path, scenario: str, action: str, directory: Path, *arguments: object) -> None:
    command = [str(binary), scenario, action, str(directory), *map(str, arguments)]
    subprocess.run(command, check=True, timeout=600)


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


def verify_planet(binary: Path, directory: Path, refinement: int, seed: int) -> None:
    start = perf_counter()
    run(binary, "planet", "reference", directory, refinement, seed, "")
    checkpoints = ["deep-0", "deep-5", "deep-16", "day-0"]
    if refinement == 0 and seed == 42:
        checkpoints += ["day-37", "changed-seed"]
    for checkpoint in checkpoints:
        if checkpoint != "changed-seed":
            run(binary, "planet", "save", directory, refinement, seed, checkpoint)
        run(binary, "planet", "resume", directory, refinement, seed, checkpoint)
    print(
        f"S09a seed {seed}, refinement {refinement} | {len(checkpoints)} fresh reloads "
        f"and independent field comparisons PASS | {perf_counter() - start:.2f} s",
        flush=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--events-only", action="store_true")
    parser.add_argument("--seed", type=int, choices=(42, 43), action="append")
    parser.add_argument("--refinement", type=int, choices=(0, 1, 2), action="append")
    arguments = parser.parse_args()
    binary = arguments.binary.resolve(strict=True)
    subprocess.run([str(binary), "clock-oracle"], check=True, timeout=600)
    with TemporaryDirectory(prefix="planet-restart-", dir=binary.parent) as output:
        directory = Path(output)
        verify_events(binary, directory)
        if not arguments.events_only:
            for refinement in arguments.refinement or (0, 1, 2):
                for seed in arguments.seed or (42, 43):
                    with TemporaryDirectory(dir=directory) as world:
                        verify_planet(binary, Path(world), refinement, seed)


if __name__ == "__main__":
    main()
