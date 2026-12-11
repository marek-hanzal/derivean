"""Exercise the released game through its MCP stdio entry point."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

from verify_atomic_tick_mcp import verify_atomic_ticks
from verify_crust_evolution_mcp import verify_crust_evolution_mcp
from verify_planet_cells_mcp import verify_planet_cells_and_snapshot_identity
from verify_planet_timeline_mcp import (
    verify_backpressure_shutdown,
    verify_generation_inspector_mcp,
    verify_planet,
    verify_planet_events,
    verify_planet_generation_boundary,
)
from verify_tectonic_plates_mcp import verify_tectonic_plates_mcp


if __name__ == "__main__":
    executable = Path(sys.argv[1] if len(sys.argv) > 1 else ".out/app/derivean").resolve()
    verify_planet(executable)
    verify_atomic_ticks(executable)
    verify_planet_generation_boundary(executable)
    verify_generation_inspector_mcp(executable)
    verify_planet_cells_and_snapshot_identity(executable)
    verify_tectonic_plates_mcp(executable)
    verify_crust_evolution_mcp(executable)
    verify_planet_events(executable)
    verify_backpressure_shutdown(executable, close_input=True)
    verify_backpressure_shutdown(executable, close_input=False)
