"""Check compressed zstd #embed resource bundles and exact byte-for-byte payloads in shipping binaries."""

from argparse import ArgumentParser
from pathlib import Path
import re
import subprocess
import sys


MANIFEST_ENTRY_PATTERN = re.compile(
    r'^    \{"([^"]+)",\s*(\d+)ULL,\s*(\d+)ULL,\s*derivean::terrain::EmbeddedResourceFilterKind::([A-Za-z0-9_]+),'
    r'\s*derivean::engine::stringIdentifier::makeCompileTimeStringIdentifier\("\1"\)\},$',
    re.MULTILINE,
)
TOTAL_SIZE_PATTERN = re.compile(r"\.totalUncompressedSizeBytes\s*=\s*(\d+)ULL,")
EMBED_PATH_PATTERN = re.compile(r'#embed\s+"([^"]+)"')


def decompress_zstd(payload: bytes) -> bytes:
    try:
        import compression.zstd as zstd_module  # type: ignore[import-not-found]

        return zstd_module.decompress(payload)
    except ImportError:
        pass
    try:
        import zstandard  # type: ignore[import-not-found]

        return zstandard.ZstdDecompressor().decompress(payload)
    except ImportError:
        pass
    result = subprocess.run(["zstd", "-d", "-c"], input=payload, capture_output=True, check=True)
    return result.stdout


def decode_second_order_sixteen_bit_delta_byte_split(encoded: bytes) -> bytes:
    if len(encoded) % 2 != 0:
        raise SystemExit(f"Filtered sixteen-bit payload has odd length: {len(encoded)}")
    element_count = len(encoded) // 2
    low_plane = encoded[:element_count]
    high_plane = encoded[element_count:]
    decoded = bytearray(len(encoded))
    previous_first = 0
    previous_second = 0
    for element_index in range(element_count):
        zigzag_value = low_plane[element_index] | (high_plane[element_index] << 8)
        residual_unsigned = ((zigzag_value >> 1) ^ (-(zigzag_value & 1))) & 0xFFFF
        predicted_value = (2 * previous_first - previous_second) & 0xFFFF
        restored_value = (predicted_value + residual_unsigned) & 0xFFFF
        output_offset = element_index * 2
        decoded[output_offset] = restored_value & 0xFF
        decoded[output_offset + 1] = (restored_value >> 8) & 0xFF
        previous_second = previous_first
        previous_first = restored_value
    return bytes(decoded)


def verify_bundle(root: Path, binary: bytes, table_filename: str, expected_resources: dict[str, Path]) -> None:
    source = (root / ".out" / "embedded" / table_filename).read_text(encoding="utf-8")
    manifest_matches = MANIFEST_ENTRY_PATTERN.findall(source)
    if not manifest_matches:
        raise SystemExit(f"{table_filename} contains no manifest entries.")

    manifest = {
        key: (int(offset_text), int(size_text), filter_kind)
        for key, offset_text, size_text, filter_kind in manifest_matches
    }
    if sorted(manifest) != sorted(expected_resources):
        raise SystemExit(f"{table_filename} contains {sorted(manifest)}, expected {sorted(expected_resources)}")

    total_size_match = TOTAL_SIZE_PATTERN.search(source)
    embed_path_match = EMBED_PATH_PATTERN.search(source)
    if not total_size_match or not embed_path_match:
        raise SystemExit(f"{table_filename} is missing totalUncompressedSizeBytes or #embed bundle path.")

    expected_total_uncompressed = int(total_size_match.group(1))
    compressed_bundle_path = Path(embed_path_match.group(1))
    compressed_bundle_bytes = compressed_bundle_path.read_bytes()
    if not compressed_bundle_bytes or compressed_bundle_bytes not in binary:
        raise SystemExit(f"Compressed bundle {compressed_bundle_path.name} missing from shipping binary.")

    decompressed_payload = decompress_zstd(compressed_bundle_bytes)
    if len(decompressed_payload) != expected_total_uncompressed:
        raise SystemExit(
            f"{table_filename} decompressed size {len(decompressed_payload)} != manifest {expected_total_uncompressed}"
        )

    for key, resource_path in expected_resources.items():
        if key.encode("utf-8") not in binary:
            raise SystemExit(f"Missing manifest key string in shipping binary: {key}")
        offset_bytes, size_bytes, filter_kind = manifest[key]
        if offset_bytes % 16 != 0:
            raise SystemExit(f"Unaligned bundle offset for {key}: {offset_bytes}")
        extracted = decompressed_payload[offset_bytes : offset_bytes + size_bytes]
        if filter_kind == "SecondOrderSixteenBitDeltaByteSplit":
            extracted = decode_second_order_sixteen_bit_delta_byte_split(extracted)
        elif filter_kind != "None":
            raise SystemExit(f"Unsupported filter kind for {key}: {filter_kind}")
        expected_bytes = resource_path.read_bytes()
        if not expected_bytes or extracted != expected_bytes:
            raise SystemExit(f"Mismatched decompressed payload for {key}")
        print(f"{key} | {len(expected_bytes)} bytes")

    saved_percent = 100.0 * (1.0 - len(compressed_bundle_bytes) / expected_total_uncompressed)
    print(
        f"[verify-resources] {table_filename}: {len(expected_resources)} entries | "
        f"{expected_total_uncompressed} -> {len(compressed_bundle_bytes)} bytes ({saved_percent:.1f}% saved)"
    )


def collect_terrain_resources(root: Path) -> dict[str, Path]:
    extension = "metallib" if sys.platform == "darwin" else "dxil"
    shaders = root / ".out" / "shaders" / "terrain" / ("metal" if sys.platform == "darwin" else "dxil")
    return {
        "shader/" + name: shaders / f"{name}.{extension}"
        for name in (
            "meso-evolution/ApplyMesoSurfaceToClipmap.comp",
            "meso-evolution/FinalizeLiveMesoTileSlot.comp",
            "meso-evolution/MesoExtendedOperators.comp",
            "meso-evolution/MesoHydraulicAndThermal.comp",
            "meso-evolution/MesoMaskFinalize.comp",
            "meso-evolution/MesoSurfaceTransportOperators.comp",
            "meso-evolution/MesoTectonicAndStratigraphy.comp",
            "meso-evolution/UpsampleMesoSeedGrid.comp",
            "prismatic-meshlets/BuildPrismaticColumnMeshlets.comp",
            "sparse-sdf/BakeSparseSdfBricks.comp",
            "sparse-sdf/EvaluateCollisionBubbleSdf.comp",
            "sparse-sdf/UpdateSparseSdfIndirection.comp",
        )
    }


def collect_render_resources(root: Path) -> dict[str, Path]:
    extension = "metallib" if sys.platform == "darwin" else "dxil"
    shaders = root / ".out" / "shaders" / ("metal" if sys.platform == "darwin" else "dxil")
    render_assets = root / "@render" / "assets"
    render_resources = {
        "shader/" + name: shaders / f"{name}.{extension}"
        for name in (
            "adaptive-terrain/AdaptiveTerrainVisibility.vert",
            "adaptive-terrain/BuildAdaptiveTerrainPatchVertices.comp",
            "adaptive-terrain/ClassifyAdaptiveTerrainRasterQueues.comp",
            "adaptive-terrain/CompactAdaptiveTerrainQuadtreeLevel.comp",
            "adaptive-terrain/SubdivideAdaptiveTerrainQuadtree.comp",
            "aurora-airglow/BakeAuroraAirglowLayer.comp",
            "aurora-airglow/BakeAuroraHemisphereRadiance.comp",
            "aurora-airglow/ReduceAuroraDiffuseIrradiance.comp",
            "contact-shadows/ComputeContactShadowsAndBentNormals.comp",
            "epipolar-god-rays/BuildEpipolarSlices.comp",
            "epipolar-god-rays/CompositeEpipolarGodRays.frag",
            "epipolar-god-rays/InterpolateEpipolarScattering.comp",
            "epipolar-god-rays/RaymarchEpipolarScattering.comp",
            "filmic-post-process/BakeAgxDisplayLookup.comp",
            "filmic-post-process/BuildLuminanceHistogram.comp",
            "filmic-post-process/DualKawaseDownsample.comp",
            "filmic-post-process/DualKawaseUpsample.frag",
            "filmic-post-process/FilmicComposite.frag",
            "filmic-post-process/FullscreenTriangle.vert",
            "filmic-post-process/ResolveEyeAdaptation.comp",
            "gpu-fluid/BuildGpuFluidMeshlets.comp",
            "gpu-fluid/CullGpuFluidMeshlets.comp",
            "gpu-fluid/GpuOpaqueFluidVisibility.frag",
            "gpu-fluid/GpuOpaqueFluidVisibility.vert",
            "gpu-fluid/GpuTranslucentFluid.frag",
            "gpu-fluid/GpuTranslucentFluid.vert",
            "gpu-meshlets/BuildGpuTerrainMeshlets.comp",
            "gpu-meshlets/ClearSoftwareVisibilityBuffer.comp",
            "gpu-meshlets/CullGpuTerrainMeshlets.comp",
            "gpu-meshlets/GpuTerrainMeshletVisibility.frag",
            "gpu-meshlets/GpuTerrainMeshletVisibilityNoCutout.frag",
            "gpu-meshlets/GpuTerrainMeshletVisibility.vert",
            "gpu-meshlets/ResetGpuIndirectCommands.comp",
            "gpu-meshlets/SoftwareRasterizeGpuMeshlets.comp",
            "gpu-surfels/CullAndBinSurfels.comp",
            "gpu-surfels/CullSurfelBricks.comp",
            "gpu-surfels/RasterizeLargeSurfelTiles.comp",
            "gpu-surfels/RasterizeSmallSurfelsDepth.comp",
            "gpu-surfels/RasterizeSmallSurfelsWinner.comp",
            "gpu-surfels/ResetSurfelFrameState.comp",
            "gpu-surfels/ResolveSurfelVisibility.comp",
            "gpu-surfels/ScatterSparseSdfSurfels.comp",
            "horizon-panorama/CompositeHorizonPanorama.frag",
            "horizon-panorama/ShadeHorizonPanoramaSlice.comp",
            "horizon-panorama/SweepHorizonPanoramaGeometry.comp",
            "planet-surface/BakeAerialPerspectiveFroxels.comp",
            "planet-surface/BakeAtmosphereTransmittance.comp",
            "planet-surface/BakeClipmapOutgoingRadiance.comp",
            "planet-surface/BakeSurfaceClipmapLighting.comp",
            "planet-surface/BakeSurfaceClipmapTerrain.comp",
            "planet-surface/CopyOpaqueDepth.frag",
            "planet-surface/PlanetSurfaceSky.frag",
            "planet-surface/PlanetSurfaceSky.vert",
            "planet-surface/PlanetSurfaceVacuumSky.frag",
            "planet-surface/VolumetricPlume.frag",
            "planet-surface/VolumetricPlume.vert",
            "prismatic-meshlets/PrismaticColumnMeshletVisibility.frag",
            "prismatic-meshlets/PrismaticColumnMeshletVisibility.vert",
            "prismatic-meshlets/ResolvePrismaticColumnVisibility.comp",
            "procedural-pbr-cache/BakeProceduralPbrSurfaceTile.comp",
            "procedural-pbr-cache/DownsampleProceduralPbrMips.comp",
            "radiance-cascades/BuildRadianceSceneProxy.comp",
            "radiance-cascades/ResolveRadianceCascades.comp",
            "radiance-cascades/TraceAndMergeRadianceCascade.comp",
            "space-sky/BakeComputedMilkyWay.comp",
            "sparse-sdf/PretraceSparseSdfCone.comp",
            "sparse-sdf/RaymarchSparseSdfVisibility.comp",
            "sparse-sdf/ResolveSparseSdfVisibility.comp",
            "sparse-sdf/TraceSparseSdfConeLighting.comp",
            "temporal-super-resolution/ApplyTemporalSuperResolutionRcas.frag",
            "temporal-super-resolution/GenerateTemporalSuperResolutionMotionVectors.comp",
            "temporal-super-resolution/ResolveTemporalSuperResolution.comp",
            "temporal-super-resolution/TemporalSuperResolutionFullscreen.vert",
            "terrain-bounce/BakeTerrainBounceRadianceMap.comp",
            "thermal-globe/ThermalGlobe.frag",
            "thermal-globe/ThermalGlobe.vert",
            "ui/InterfaceOverlay.frag",
            "ui/InterfaceOverlay.vert",
            "unified-fluid/ApplySubmergedCaustics.frag",
            "unified-fluid/ClearFluidParticleGrid.comp",
            "unified-fluid/CompositeNarrowRangeFluidSurface.frag",
            "unified-fluid/CompositeUnderwaterExtinction.frag",
            "unified-fluid/CompositeUnderwaterGodRays.frag",
            "unified-fluid/EmitFluidParticlesFromShallowWater.comp",
            "unified-fluid/FilterNarrowRangeFluidDepth.comp",
            "unified-fluid/GridToParticleAndCollideFluid.comp",
            "unified-fluid/ParticleToGridFluidTransfer.comp",
            "unified-fluid/ReconstructShorelineWaveletField.comp",
            "unified-fluid/ShallowWaterClipmapInit.comp",
            "unified-fluid/ShallowWaterIntegrateAndFlowPatch.comp",
            "unified-fluid/ShallowWaterPipeFlux.comp",
            "unified-fluid/SplatFluidParticles.vert",
            "unified-fluid/SplatFluidParticlesDepth.frag",
            "unified-fluid/SplatFluidParticlesThickness.frag",
            "unified-fluid/UpdateFluidParticleGrid.comp",
            "unified-fluid/UpdateShorelineWaveletSpectrum.comp",
            "virtual-shadow-maps/AllocateVirtualShadowPages.comp",
            "virtual-shadow-maps/ClearVirtualShadowDirtyPages.vert",
            "virtual-shadow-maps/CullAdaptivePatchesForDirtyVirtualShadowPages.comp",
            "virtual-shadow-maps/MarkVirtualShadowPages.comp",
            "virtual-shadow-maps/PrepareVirtualShadowPages.comp",
            "virtual-shadow-maps/RenderVirtualShadowPage.frag",
            "virtual-shadow-maps/RenderVirtualShadowPage.vert",
            "virtual-shadow-maps/VirtualShadowDepthOnly.frag",
            "virtual-terrain-texturing/AllocateVirtualTerrainPages.comp",
            "virtual-terrain-texturing/BakeVirtualTerrainPages.comp",
            "virtual-terrain-texturing/CompressVirtualTerrainPagesBc7.comp",
            "virtual-terrain-texturing/MarkVirtualTerrainPages.comp",
            "virtual-terrain-texturing/PrepareVirtualTerrainPages.comp",
            "visibility-bitmask-occlusion/ComputeVisibilityBitmaskOcclusion.comp",
            "visibility-bitmask-occlusion/FilterVisibilityBitmaskOcclusion.comp",
            "visibility-buffer/BuildHiZMultiMip.comp",
            "visibility-buffer/ClassifyDeferredShadingTiles.comp",
            "visibility-buffer/DeferredFullscreen.vert",
            "visibility-buffer/DeferredSurfaceShadingClay.frag",
            "visibility-buffer/DeferredSurfaceShadingFastFroxel.frag",
            "visibility-buffer/DeferredSurfaceShadingFull.frag",
            "visibility-buffer/DeferredTileClay.frag",
            "visibility-buffer/DeferredTileCoarseFastDryDual.frag",
            "visibility-buffer/DeferredTileCoarseFastDrySingle.frag",
            "visibility-buffer/DeferredTileCoarseFastDryTriplanar.frag",
            "visibility-buffer/DeferredTileCoarseFastVirtualTerrain.frag",
            "visibility-buffer/DeferredTileCoarseFastWetSingle.frag",
            "visibility-buffer/DeferredTileCoarseGeneralFastFroxel.frag",
            "visibility-buffer/DeferredTileCoarseVrsComposite.frag",
            "visibility-buffer/DeferredTileFastDryDual.frag",
            "visibility-buffer/DeferredTileFastDrySingle.frag",
            "visibility-buffer/DeferredTileFastDryTriplanar.frag",
            "visibility-buffer/DeferredTileFastVirtualTerrain.frag",
            "visibility-buffer/DeferredTileFastWetSingle.frag",
            "visibility-buffer/DeferredTileGeneralFastFroxel.frag",
            "visibility-buffer/DeferredTileQuad.vert",
            "visibility-buffer/DynamicSurfaceVoxelVisibility.vert",
            "visibility-buffer/ResetDeferredTileClassification.comp",
            "visibility-buffer/ResolveDynamicVoxelVisibility.comp",
            "visibility-buffer/ResolveGpuMeshletVisibility.comp",
            "visibility-buffer/ResolveOpaqueFluidVisibility.comp",
            "visibility-buffer/SyncVisibilityDepth.comp",
            "visibility-buffer/VisibilityWriteInstanced.frag",
            "volumetric-clouds/RaymarchSkyAndVolumetricClouds.comp",
            "volumetric-clouds/ResolveSkyAndVolumetricCloudsTemporal.comp",
            "volumetric-clouds/StepVolumetricCloudAdvection.comp",
            "volumetric-clouds/StepVolumetricCloudVelocity.comp",
            "volumetric-fog/ApplyVolumetricFog.frag",
            "volumetric-fog/InjectVolumetricFogFroxels.comp",
            "volumetric-fog/IntegrateVolumetricFogFroxels.comp",
            "volumetric-shadows/BakeVolumetricBeerShadowMap.comp",
        )
    }
    render_resources["fonts/Inter.ttf"] = render_assets / "fonts" / "Inter.ttf"
    render_resources["fonts/JetBrainsMono-Medium.ttf"] = render_assets / "fonts" / "JetBrainsMono-Medium.ttf"
    render_resources["image/space/moon.webp"] = render_assets / "space" / "moon.webp"
    return render_resources


def collect_catalog_resources(root: Path) -> dict[str, Path]:
    extension = "metallib" if sys.platform == "darwin" else "dxil"
    shaders = root / ".out" / "shaders" / "catalog" / ("metal" if sys.platform == "darwin" else "dxil")
    interface_directory = root / "@catalog" / "ui"
    resources = {
        "shader/" + name: shaders / f"{name}.{extension}"
        for name in (
            "CatalogTurntable.vert",
            "CatalogBakeSpecimenVolume.comp",
            "CatalogBuildPrismaticColumns.comp",
            "CatalogPrismaticColumnsDepthOnly.frag",
            "CatalogPrismaticColumnsShadow.vert",
            "CatalogPrismaticColumnsVisibility.frag",
            "CatalogPrismaticColumnsVisibility.vert",
            "CatalogTurntableRaymarch.comp",
            "CatalogTurntableResolveLandform.comp",
            "CatalogTurntableResolveColumns.comp",
            "CatalogTurntableShade.frag",
            "CatalogMacroBakeHeightfield.comp",
            "CatalogMacroBakeOcclusion.comp",
            "CatalogMacroSubdivideQuadtree.comp",
            "CatalogMacroSkyBackdrop.frag",
            "CatalogMacroLandscape.vert",
            "CatalogMacroLandscape.frag",
            "CatalogMacroWaterSurface.vert",
            "CatalogMacroWaterSurface.frag",
            "CatalogReferenceGrid.frag",
        )
    }
    resources["catalog.rcss"] = interface_directory / "catalog.rcss"
    resources["catalog.rml"] = interface_directory / "catalog.rml"
    return resources


def collect_sandbox_resources(root: Path) -> dict[str, Path]:
    interface_directory = root / "@sandbox" / "ui"
    return {
        "sandbox.rcss": interface_directory / "sandbox.rcss",
        "sandbox.rml": interface_directory / "sandbox.rml",
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="Path to shipping executable binary")
    parser.add_argument(
        "--target",
        choices=("app", "catalog", "sandbox"),
        default="app",
        help="Target module whose embedded resource bundles should be verified",
    )
    arguments = parser.parse_args()

    repository_root = Path(__file__).resolve().parents[2]
    executable_bytes = arguments.binary.read_bytes()

    if arguments.target == "app":
        assets = repository_root / "@app" / "assets"
        verify_bundle(
            repository_root,
            executable_bytes,
            "ApplicationResources.cpp",
            {name: assets / name for name in ("ui/desktop.rml", "ui/desktop.rcss")},
        )
    elif arguments.target == "catalog":
        verify_bundle(
            repository_root,
            executable_bytes,
            "CatalogResources.cpp",
            collect_catalog_resources(repository_root),
        )
    elif arguments.target == "sandbox":
        verify_bundle(
            repository_root,
            executable_bytes,
            "SandboxResources.cpp",
            collect_sandbox_resources(repository_root),
        )

    verify_bundle(
        repository_root,
        executable_bytes,
        "TerrainResources.cpp",
        collect_terrain_resources(repository_root),
    )

    verify_bundle(
        repository_root,
        executable_bytes,
        "RenderResources.cpp",
        collect_render_resources(repository_root),
    )
