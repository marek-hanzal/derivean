"""Check the game through local sockets, including transport, displaced terrain and cold restart."""

from argparse import ArgumentParser
from pathlib import Path

from verify_atomic_tick_mcp import verify_atomic_ticks
from verify_checkpoint_mcp import verify_checkpoints
from verify_local_socket import verify_local
from verify_planet_cells_mcp import verify_planet_cells_and_snapshot_identity
from verify_planet_timeline_mcp import verify_planet_generation_boundary


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, nargs="?", default=Path(".out/app/derivean"))
    parser.add_argument("--solar-day", action="store_true", help="Also evolve beyond the first solar day.")
    parser.add_argument("--generation", action="store_true",
                        help="Also check terrain on both seeds and direct, staged and restored runs to live time.")
    arguments = parser.parse_args()
    executable = arguments.executable.resolve()
    verify_atomic_ticks(executable)
    verify_checkpoints(executable, generation=arguments.generation)
    verify_planet_generation_boundary(executable, evolve=arguments.generation)
    verify_planet_cells_and_snapshot_identity(executable, solar_day=arguments.solar_day)
    verify_local(executable)
