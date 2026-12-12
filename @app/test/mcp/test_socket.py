"""Optional release smoke through local sockets, separate from the CPU checks."""

from pathlib import Path
import sys

from verify_atomic_tick_mcp import verify_atomic_ticks
from verify_checkpoint_mcp import verify_checkpoints
from verify_local_socket import verify_local
from verify_material_transfer_mcp import verify_material_transfers
from verify_planet_cells_mcp import verify_planet_cells_and_snapshot_identity
from verify_planet_timeline_mcp import verify_planet_generation_boundary


if __name__ == "__main__":
    executable = Path(sys.argv[1] if len(sys.argv) > 1 else ".out/app/derivean").resolve()
    verify_atomic_ticks(executable)
    verify_material_transfers(executable)
    verify_checkpoints(executable)
    verify_planet_generation_boundary(executable)
    verify_planet_cells_and_snapshot_identity(executable)
    verify_local(executable)
