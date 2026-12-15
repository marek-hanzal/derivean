"""Check the embedded resource tables and their complete payloads in the release binary."""

from pathlib import Path
import re
import sys


def verify(binary, table, resources):
    source = (root / ".out" / "embedded" / table).read_text(encoding="utf-8")
    keys = re.findall(r'^    \{"([^"]+)", k', source, re.MULTILINE)
    if sorted(keys) != sorted(resources):
        raise SystemExit(f"{table} contains {keys}, expected {sorted(resources)}")
    for key, path in resources.items():
        data = path.read_bytes()
        if not data or data not in binary or key.encode() not in binary:
            raise SystemExit(f"Missing resource or mismatched payload for {key}")
        print(f"{key} | {len(data)} bytes")


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    executable = Path(sys.argv[1]).read_bytes()
    assets = root / "@app" / "assets"
    verify(executable, "ApplicationResources.cpp",
           {name: assets / name for name in ("fonts/Inter.ttf", "fonts/JetBrainsMono-Medium.ttf",
                                             "ui/desktop.rml", "ui/desktop.rcss")})
    extension = "metallib" if sys.platform == "darwin" else "dxil"
    shaders = root / ".out" / "shaders" / ("metal" if sys.platform == "darwin" else "dxil")
    verify(executable, "RenderResources.cpp",
           {"shader/" + name: shaders / f"{name}.{extension}"
            for name in ("ui/InterfaceOverlay.vert", "ui/InterfaceOverlay.frag",
                         "matter/OpaqueSurface.vert", "matter/OpaqueSurface.frag",
                         "voxel-render/FlightPage.vert", "voxel-render/FlightVoxel.vert", "voxel-render/FlightVoxel.frag",
                         "voxel-render/FlightSurface.vert", "voxel-render/FlightSurface.frag",
                         "voxel-render/FlightCoverage.frag", "voxel-render/FlightNativeCoverage.frag",
                         "voxel-render/ResolveFlightCoverage.vert",
                         "voxel-render/ResolveFlightCoverage.frag",
                         "voxel-render/FlightInterface.frag", "voxel-render/FlightBoundary.frag",
                         "voxel-render/FlightResolve.frag", "voxel-render/CompositeFlightVoxel.frag",
                         "voxel-render/VoxelTerrain.vert", "voxel-render/VoxelTerrain.frag")})
