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
           {name: assets / name for name in ("ui/desktop.rml", "ui/desktop.rcss")})
    extension = "metallib" if sys.platform == "darwin" else "dxil"
    shaders = root / ".out" / "shaders" / ("metal" if sys.platform == "darwin" else "dxil")
    render_assets = root / "@render" / "assets"
    render_resources = {
        "shader/" + name: shaders / f"{name}.{extension}"
        for name in (
            "gpu-fluid/BuildGpuFluidMeshlets.comp",
            "gpu-fluid/CullGpuFluidMeshlets.comp",
            "gpu-fluid/GpuOpaqueFluidDepthOnly.frag",
            "gpu-fluid/GpuOpaqueFluidDepthOnly.vert",
            "gpu-fluid/GpuOpaqueFluidVisibility.frag",
            "gpu-fluid/GpuOpaqueFluidVisibility.vert",
            "gpu-fluid/GpuTranslucentFluid.frag",
            "gpu-fluid/GpuTranslucentFluid.vert",
            "gpu-meshlets/BuildGpuTerrainMeshlets.comp",
            "gpu-meshlets/CullGpuTerrainMeshlets.comp",
            "gpu-meshlets/GpuTerrainMeshletDepthOnly.vert",
            "gpu-meshlets/GpuTerrainMeshletVisibility.frag",
            "gpu-meshlets/GpuTerrainMeshletVisibilityNoCutout.frag",
            "gpu-meshlets/GpuTerrainMeshletVisibility.vert",
            "gpu-meshlets/ResetGpuIndirectCommands.comp",
            "gpu-surfels/CullAndBinSurfels.comp",
            "gpu-surfels/CullSurfelBricks.comp",
            "gpu-surfels/RasterizeLargeSurfelTiles.comp",
            "gpu-surfels/RasterizeSmallSurfelsDepth.comp",
            "gpu-surfels/RasterizeSmallSurfelsWinner.comp",
            "gpu-surfels/ResetSurfelFrameState.comp",
            "gpu-surfels/ResolveSurfelVisibility.comp",
            "gpu-surfels/ScatterSparseSdfSurfels.comp",
            "hdr-bloom/HdrBloomComposite.frag",
            "hdr-bloom/HdrBloomDownsample.comp",
            "hdr-bloom/HdrBloomFullscreen.vert",
            "hdr-bloom/HdrBloomUpsample.frag",
            "planet-surface/BakeAerialPerspectiveFroxels.comp",
            "planet-surface/BakeAtmosphereTransmittance.comp",
            "planet-surface/BakeClipmapOutgoingRadiance.comp",
            "planet-surface/BakeSurfaceClipmapLighting.comp",
            "planet-surface/BakeSurfaceClipmapTerrain.comp",
            "planet-surface/CopyOpaqueDepth.frag",
            "planet-surface/DynamicSurfaceVoxel.vert",
            "planet-surface/PlanetSurfaceSky.frag",
            "planet-surface/PlanetSurfaceSky.vert",
            "planet-surface/PlanetSurfaceSkyAtmosphere.frag",
            "planet-surface/PlanetSurfaceVacuumSky.frag",
            "planet-surface/SurfaceDepthOnly.frag",
            "planet-surface/VolumetricPlume.frag",
            "planet-surface/VolumetricPlume.vert",
            "procedural-pbr-cache/BakeProceduralPbrSurfaceTile.comp",
            "procedural-pbr-cache/DownsampleProceduralPbrMips.comp",
            "screen-space-occlusion/ComputeScreenSpaceOcclusionVisibility.comp",
            "screen-space-occlusion/FilterScreenSpaceOcclusion.comp",
            "sdf-global-illumination/FilterSdfGlobalIllumination.comp",
            "sdf-global-illumination/TraceSdfGlobalIllumination.comp",
            "space-sky/BakeComputedMilkyWay.comp",
            "sparse-sdf/BakeSparseSdfBricks.comp",
            "sparse-sdf/EvaluateCollisionBubbleSdf.comp",
            "sparse-sdf/PretraceSparseSdfCone.comp",
            "sparse-sdf/RaymarchSparseSdfVisibility.comp",
            "sparse-sdf/RefineColumnarSharpSparseSdf.comp",
            "sparse-sdf/RefineFacetedSharpSparseSdf.comp",
            "sparse-sdf/ResolveSparseSdfVisibility.comp",
            "sparse-sdf/TraceSparseSdfConeLighting.comp",
            "sparse-sdf/UpdateSparseSdfIndirection.comp",
            "temporal-antialiasing/GenerateTemporalMotionVectors.comp",
            "temporal-antialiasing/ResolveTemporalAntialiasing.comp",
            "thermal-globe/ThermalGlobe.frag",
            "thermal-globe/ThermalGlobe.vert",
            "ui/InterfaceOverlay.frag",
            "ui/InterfaceOverlay.vert",
            "visibility-buffer/BuildHiZMultiMip.comp",
            "visibility-buffer/DeferredFullscreen.vert",
            "visibility-buffer/DeferredSurfaceShadingFastFroxel.frag",
            "visibility-buffer/DeferredSurfaceShadingFull.frag",
            "visibility-buffer/DynamicSurfaceVoxelVisibility.vert",
            "visibility-buffer/ResolveDynamicVoxelVisibility.comp",
            "visibility-buffer/ResolveGpuMeshletVisibility.comp",
            "visibility-buffer/ResolveOpaqueFluidVisibility.comp",
            "visibility-buffer/SyncVisibilityDepth.comp",
            "visibility-buffer/VisibilityWriteInstanced.frag",
        )
    }
    render_resources["fonts/Inter.ttf"] = render_assets / "fonts" / "Inter.ttf"
    render_resources["fonts/JetBrainsMono-Medium.ttf"] = render_assets / "fonts" / "JetBrainsMono-Medium.ttf"
    render_resources["image/space/moon.webp"] = render_assets / "space" / "moon.webp"
    render_resources["volume/corona/psi-2020-electron-density.r16f"] = (
        render_assets / "corona" / "psi-2020-electron-density.r16f"
    )
    verify(executable, "RenderResources.cpp", render_resources)
