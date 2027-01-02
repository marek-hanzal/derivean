#include "runner/fn/RunGpuContractSuites.hpp"

#include "GpuContractTests.hpp"

#include <RmlUi/Core/Context.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <iterator>
#include <string_view>

namespace derivean::application::test {
namespace {

struct GpuContractSuite {
    std::string_view selector;
    const char* timingLabel;
    bool (*run)(const GpuContractContext&);
};

template <auto verify> bool runDeviceContract(const GpuContractContext& context) {
    return verify(context.graphicsDevice);
}

constexpr GpuContractSuite suites[]{
    {"embedded-resources", "embeddedResources", runDeviceContract<verifyEmbeddedResourceBundles>},
    {"hud-upload-retry", "hudUploadRecovery", runDeviceContract<verifyHudUploadRecovery>},
    {"desktop", "desktop", runDeviceContract<verifyDesktop>},
    {"orbital-globe", "orbitalGlobe", runDeviceContract<verifyOrbitalGlobe>},
    {"planet-surface", "planetSurface", runDeviceContract<verifyPlanetSurface>},
    {"surface-lighting", "surfaceLighting", runDeviceContract<verifySurfaceLighting>},
    {"surface-flow-stress", "surfaceFlowStress", runDeviceContract<verifySurfaceFlowStress>},
    {"flight-2000ms", "flight2000MetersPerSecond", runDeviceContract<verifyHighSpeedFlight2000MetersPerSecond>},
    {"gpu-meshlets-hiz-fluid", "gpuMeshletsHiZFluid", runDeviceContract<verifyGpuMeshletsHiZFluidGpu>},
    {"gpu-driven-indirect", "gpuDrivenIndirect", runDeviceContract<verifyGpuDrivenIndirectGpu>},
    {"renderer-performance", "rendererPerformance", runDeviceContract<verifyRendererPerformance>},
    {"solar-optics", "solarOptics", runDeviceContract<verifySolarOptics>},
    {"self-healing-cache", "selfHealingCache", runDeviceContract<verifySelfHealingChunkCacheAndCullingBounds>},
    {"volumetric-plume", "volumetricPlume", runDeviceContract<verifyVolumetricPlumeGpu>},
    {"volumetric-clouds", "volumetricClouds", runDeviceContract<verifyVolumetricCloudsGpu>},
    {"atmosphere-optics", "atmosphereOptics", runDeviceContract<verifyAtmosphereOpticsGpu>},
    {"aurora-airglow", "auroraAirglow", runDeviceContract<verifyAuroraAirglowGpu>},
    {"gpu-surfels", "gpuSurfels", runDeviceContract<verifyGpuSurfelRasterizerGpu>},
    {"procedural-pbr-cache", "proceduralPbrCache", runDeviceContract<verifyProceduralPbrCacheGpu>},
    {"terrain-polish", "terrainPolish", runDeviceContract<verifyTerrainPolishGpu>},
    {"live-meso-integration", "liveMesoIntegration", runDeviceContract<verifyLiveMesoPlanetIntegrationGpu>},
    {"async-jolt-dma", "asyncJoltDma", runDeviceContract<verifyAsyncJoltDmaReadbackGpu>},
    {"surface-anchor-slots", "surfaceAnchorSlots", runDeviceContract<verifySurfaceAnchorSlotsGpu>},
    {"material-inventory", "materialInventory", runDeviceContract<verifyMaterialInventoryGpu>},
    {"horizon-panorama", "horizonPanorama", runDeviceContract<verifyHorizonPanoramaGpu>},
    {"performance-benchmark-gate", "performanceBenchmarkGate", runDeviceContract<verifyPerformanceBenchmarkGate>},
    {"planet-tour-verifier", "planetTourVerifier", runDeviceContract<verifyPlanetTourVerifierContracts>},
    {"virtual-shadow-maps", "virtualShadowMaps", runDeviceContract<verifyVirtualShadowMapsGpu>},
    {"virtual-terrain-texturing", "virtualTerrainTexturing", runDeviceContract<verifyVirtualTerrainTexturingGpu>},
    {"filmic-post-process", "filmicPostProcess", runDeviceContract<verifyFilmicPostProcessGpu>},
    {"temporal-super-resolution", "temporalSuperResolution", runDeviceContract<verifyTemporalSuperResolutionGpu>},
    {"pipeline-cache-prewarm", "pipelineCachePrewarm", runDeviceContract<verifyPipelineCacheAndPrewarmGpu>},
    {"visibility-bitmask-ao", "visibilityBitmaskOcclusion", runDeviceContract<verifyVisibilityBitmaskOcclusionGpu>},
    {"octahedral-fp16", "octahedralFp16", runDeviceContract<verifyOctahedralNormalsAndFp16Gpu>},
    {"quantized-meshlet-vertices", "quantizedMeshletVertices", runDeviceContract<verifyQuantizedMeshletVerticesGpu>},
    {"frame-pacing-quiet-mode", "framePacingQuietMode", runDeviceContract<verifyFramePacingAndQuietModeGpu>},
    {"epipolar-god-rays", "epipolarGodRays", runDeviceContract<verifyEpipolarGodRaysGpu>},
    {"volumetric-fog", "volumetricFog", runDeviceContract<verifyVolumetricFogGpu>},
    {"wave-tile-classification", "waveTileClassification", runDeviceContract<verifyWaveTileClassificationGpu>},
    {"unified-memory-fast-path", "unifiedMemoryFastPath", runDeviceContract<verifyUnifiedMemoryFastPathGpu>},
    {"radiance-cascades", "radianceCascades", runDeviceContract<verifyRadianceCascadesGpu>},
    {"render-graph-aliasing", "renderGraphTransientAliasing", runDeviceContract<verifyRenderGraphTransientAliasingGpu>},
    {"async-compute-overlap", "asyncComputeOverlap", runDeviceContract<verifyAsyncComputeOverlapGpu>},
    {"hdr-display-output", "hdrDisplayOutput", runDeviceContract<verifyHdrDisplayOutputGpu>},
    {"variable-rate-shading", "variableRateShading", runDeviceContract<verifyVariableRateShadingGpu>},
    {"gpu-software-rasterizer", "gpuSoftwareRasterizer", runDeviceContract<verifyGpuSoftwareRasterizerGpu>},
    {"unified-gpu-fluid", "unifiedGpuFluid", runDeviceContract<verifyUnifiedGpuFluidPipelineGpu>},
    {"zero-growth-extreme-lod", "zeroGrowthExtremeLod", runDeviceContract<verifyZeroGrowthExtremeLodGpu>},
};

} // namespace

bool runSelectedGpuContract(const char* selector, const GpuContractContext& context) {
    const auto start = std::chrono::steady_clock::now();
    const std::string_view name(selector);
    const auto suite = std::find_if(std::begin(suites), std::end(suites), [&](const GpuContractSuite& entry) {
        return !name.empty() && (name == entry.selector || name == entry.timingLabel);
    });
    bool passed = false;
    if (name == "terrain-visual-audit") {
        passed = runTerrainVisualAuditGpu(context.graphicsDevice);
    } else if (name == "terrain-foundation-audit") {
        passed = runTerrainFoundationAuditGpu(context.graphicsDevice);
    } else if (name == "archetype-showcase") {
        passed = runTerrainArchetypeShowcaseGpu(context.graphicsDevice);
    } else if (suite == std::end(suites)) {
        std::fprintf(stderr, "[test-gpu] unknown --only suite: %s\n", selector);
    } else {
        passed = suite->run(context);
    }
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::printf("[test-gpu] suite=%s result=%s elapsed=%.2fs\n", selector, passed ? "PASS" : "FAIL", seconds);
    return passed;
}

GpuContractResults runFullGpuContracts(const GpuContractContext& context) {
    GpuContractResults results;
    for (const auto& suite : suites) {
        const auto start = std::chrono::steady_clock::now();
        const bool passed = suite.run(context);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::printf("[test-gpu] timing %-22s = %5.2fs (%s)\n", suite.timingLabel, seconds, passed ? "PASS" : "FAIL");
        results.passed &= passed;
        results.summaryResults.emplace_back(suite.timingLabel, passed);
    }
    return results;
}

void printGpuContractSummary(const GpuContractResults& results) {
    for (const auto& [label, passed] : results.summaryResults) {
        std::printf(" | %s=%s", label, passed ? "PASS" : "FAIL");
    }
}

} // namespace derivean::application::test
