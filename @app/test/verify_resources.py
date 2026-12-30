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
    render_assets = root / "@render" / "assets"
    render_resources = {
        "shader/" + name: shaders / f"{name}.{extension}"
        for name in (
            "archetype-fluid/ArchetypeOpaqueFluid.frag",
            "archetype-fluid/ArchetypeOpaqueFluid.vert",
            "archetype-fluid/ArchetypeOpaqueFluidDepthOnly.frag",
            "archetype-fluid/ArchetypeOpaqueFluidDepthOnly.vert",
            "archetype-fluid/ArchetypeTranslucentFluid.frag",
            "archetype-fluid/ArchetypeTranslucentFluid.vert",
            "archetype-instances/ArchetypeInstance.frag",
            "archetype-instances/ArchetypeInstance.vert",
            "hdr-bloom/HdrBloomComposite.frag",
            "hdr-bloom/HdrBloomDownsample.comp",
            "hdr-bloom/HdrBloomFullscreen.vert",
            "hdr-bloom/HdrBloomUpsample.comp",
            "planet-surface/BakeAerialPerspectiveFroxels.comp",
            "planet-surface/BakeAtmosphereTransmittance.comp",
            "planet-surface/BakeClipmapOutgoingRadiance.comp",
            "planet-surface/BakeSurfaceClipmapLighting.comp",
            "planet-surface/CopyOpaqueDepth.frag",
            "planet-surface/DynamicSurfaceVoxel.vert",
            "planet-surface/DynamicSurfaceVoxel.frag",
            "planet-surface/PlanetSurfaceSky.vert",
            "planet-surface/PlanetSurfaceSky.frag",
            "planet-surface/PlanetSurfaceSkyAtmosphere.frag",
            "planet-surface/PlanetSurfaceVacuumSky.frag",
            "planet-surface/SurfaceDepthOnly.frag",
            "planet-surface/VolumetricPlume.vert",
            "planet-surface/VolumetricPlume.frag",
            "planet-surface/VolumetricTerrain.vert",
            "planet-surface/VolumetricTerrain.frag",
            "planet-surface/VolumetricTerrainDepthOnly.vert",
            "planet-surface/VolumetricTerrainTerrestrialFroxel.frag",
            "screen-space-occlusion/ComputeScreenSpaceOcclusion.comp",
            "screen-space-occlusion/FilterScreenSpaceOcclusion.comp",
            "space-sky/BakeComputedMilkyWay.comp",
            "stratigraphic-shell/StratigraphicShellEvaluate.comp",
            "terrain-tile/CdlodTerrain.vert",
            "terrain-tile/CdlodTerrainDepthOnly.vert",
            "three-band-terrain/BreaklineMeshlet.vert",
            "three-band-terrain/BreaklineMeshlet.frag",
            "three-band-terrain/HorizonEnvelopeRing.vert",
            "three-band-terrain/HorizonEnvelopeRing.frag",
            "ui/InterfaceOverlay.vert",
            "ui/InterfaceOverlay.frag",
            "thermal-globe/ThermalGlobe.vert",
            "thermal-globe/ThermalGlobe.frag",
        )
    }
    render_resources["image/space/moon.webp"] = render_assets / "space" / "moon.webp"
    render_resources["volume/corona/psi-2020-electron-density.r16f"] = (
        render_assets / "corona" / "psi-2020-electron-density.r16f"
    )
    verify(executable, "RenderResources.cpp", render_resources)
