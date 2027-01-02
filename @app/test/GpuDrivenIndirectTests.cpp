// Cohesive GPU contract test suite (311 lines): verifies Issue #717 GPU-driven indirect rendering, real Reversed-Z
// Hi-Z occlusion culling, conservative ridge-peek zero-popping, camera-cut fallback, TSR/DRS scale-change Hi-Z reset
// & steady-DRS Hi-Z culling, determinism, and < 0.5 ms steady-state CPU draw-encode budget.
#include "AdaptiveTerrainReadbackSnapshot.hpp"
#include "GpuContractTests.hpp"
#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "planet-surface/schema/GpuDrivenSceneTelemetry.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/quaternion.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

// Builds an ocean-backed planetary scene with a towering foreground mountain ridge directly along +east so patches and
// ocean meshlets behind the ridge are genuinely occluded in the Reversed-Z Hi-Z pyramid while peeking reveals them.
[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildOccludingRidgeWithOceanRelief(std::uint64_t revision) {
    using namespace engine::surfaceExplorer;
    const auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        2U, gpuMeshletsTestPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 717U;
    planetary->referenceRadiusMeters = gpuMeshletsTestPlanetRadiusMeters;
    planetary->cellElevationsMeters.assign(cellCount, -35.0);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-35.0));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 286.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, {0.30f, 0.27f, 0.24f});
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 35.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.0f);
    planetary->processFields.valid = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.45f);
    planetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 320.0f);
    planetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.85f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(8.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 717U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;

    const auto anchorExplorer = makeTestSurfaceExplorer(true, 30.0, 0.5 * std::numbers::pi, 0.0, {0.0, 0.0});
    const auto ridgeSynthetic = buildSyntheticSurfaceRelief(
        anchorExplorer, gpuMeshletsTestPlanetRadiusMeters, 8.0, 256U, revision,
        [](double eastMeters, double southMeters, double& elevationMetersOut, float& temperatureKelvinOut,
           glm::vec3& matteAlbedoOut) {
            const double wallCenterEastMeters = 220.0;
            const double wallDeltaEast = eastMeters - wallCenterEastMeters;
            const double ridgeProfile = 340.0 * std::exp(-(wallDeltaEast * wallDeltaEast) / (2.0 * 48.0 * 48.0));
            const double foregroundFloor = eastMeters < wallCenterEastMeters
                                               ? 12.0
                                               : std::max(-35.0, 12.0 - (eastMeters - wallCenterEastMeters) * 0.25);
            const double gentleCrestUndulation = 14.0 * std::sin(southMeters * 0.012);
            elevationMetersOut = foregroundFloor + ridgeProfile + (ridgeProfile > 20.0 ? gentleCrestUndulation : 0.0);
            temperatureKelvinOut = 286.0f;
            matteAlbedoOut = {0.34f, 0.30f, 0.26f};
        });
    relief.localFlow = ridgeSynthetic.localFlow;
    return relief;
}

[[nodiscard]] std::vector<engine::surfaceBolides::DynamicSurfaceVoxelInstance> buildTestDynamicBoulders(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters) {
    std::vector<engine::surfaceBolides::DynamicSurfaceVoxelInstance> boulders;
    boulders.reserve(16U);
    for (std::uint32_t index = 0U; index < 16U; ++index) {
        const std::uint32_t columnIndex = index % 8U;
        const std::uint32_t rowIndex = index / 8U;
        const double eastOffsetMeters = 35.0 + static_cast<double>(columnIndex) * 6.0;
        const double southOffsetMeters = -20.0 + static_cast<double>(rowIndex) * 40.0;
        const glm::dvec3 chartPoint{eastOffsetMeters, 30.0 + planetRadiusMeters, southOffsetMeters};
        const glm::dvec3 worldPoint = engine::surfaceExplorer::surfaceDirectionToWorld(explorer, chartPoint);
        boulders.push_back(engine::surfaceBolides::DynamicSurfaceVoxelInstance{
            .worldPositionMeters = worldPoint,
            .worldOrientation = glm::quat{1.0f, 0.0f, 0.0f, 0.0f},
            .voxelEdgeMeters = 1.6f,
            .matteAlbedoRgb = {0.38f, 0.34f, 0.30f},
            .temperatureKelvin = 290.0f,
            .materialSeed = 0x100U + index,
        });
    }
    return boulders;
}

[[nodiscard]] bool verifySurfaceImageHasNonBlackFinitePixels(const SDL_Surface& surface) noexcept {
    std::size_t nonBlackPixelCount = 0U;
    for (int row = 0; row < surface.h; ++row) {
        const auto* rowBytes = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = 0; column < surface.w; ++column) {
            const int offset = column * 3;
            if (rowBytes[offset + 0] > 4U || rowBytes[offset + 1] > 4U || rowBytes[offset + 2] > 4U) {
                ++nonBlackPixelCount;
            }
        }
    }
    return nonBlackPixelCount > static_cast<std::size_t>(surface.w * surface.h) / 4U;
}

} // namespace

bool verifyGpuDrivenIndirectGpu(render::device::GraphicsDevice& graphicsDevice) {
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer warmRenderer;
    render::world::PlanetSurfaceRenderer coldPeekRenderer;
    render::world::PlanetSurfaceRenderer coldTeleportRenderer;
    if (!skyTextures.initialize(graphicsDevice) || !warmRenderer.initialize(graphicsDevice) ||
        !coldPeekRenderer.initialize(graphicsDevice) || !coldTeleportRenderer.initialize(graphicsDevice)) {
        warmRenderer.release();
        coldPeekRenderer.release();
        coldTeleportRenderer.release();
        skyTextures.release();
        return false;
    }

    const auto relief = buildOccludingRidgeWithOceanRelief(71701U);
    render::world::PlanetSurfaceDrawOptions drawOptions = makeClearDaylightDrawOptions();
    drawOptions.allowProgressiveChunkStreaming = false;
    const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout({0.52, 0.72, 0.45});
    constexpr std::uint32_t widthPixels = 640U;
    constexpr std::uint32_t heightPixels = 360U;

    // 1. Cold frame behind the occluding ridge -> warm frame at the exact same pose -> verify real Hi-Z culling!
    const auto behindRidgePose = makeTestSurfaceExplorer(true, 18.0, 0.5 * std::numbers::pi, 0.04, {0.0, 0.0});
    const auto frameCold = renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, behindRidgePose, relief,
                                                     skyLayout, drawOptions, widthPixels, heightPixels);
    const bool coldSyncOk = warmRenderer.synchronizeGpuDrivenTelemetry();
    const render::world::GpuDrivenSceneTelemetry coldTelemetry = warmRenderer.gpuDrivenTelemetry();

    const auto frameWarmOne = renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, behindRidgePose,
                                                        relief, skyLayout, drawOptions, widthPixels, heightPixels);
    const bool warmOneSyncOk = warmRenderer.synchronizeGpuDrivenTelemetry();
    const render::world::GpuDrivenSceneTelemetry warmOneTelemetry = warmRenderer.gpuDrivenTelemetry();
    const AdaptiveTerrainReadbackSnapshot warmOneSnapshot =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, warmRenderer.adaptiveTerrainRenderer());

    const auto frameWarmTwo = renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, behindRidgePose,
                                                        relief, skyLayout, drawOptions, widthPixels, heightPixels);
    const bool warmTwoSyncOk = warmRenderer.synchronizeGpuDrivenTelemetry();
    const render::world::GpuDrivenSceneTelemetry warmTwoTelemetry = warmRenderer.gpuDrivenTelemetry();
    const AdaptiveTerrainReadbackSnapshot warmTwoSnapshot =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, warmRenderer.adaptiveTerrainRenderer());

    const bool realHiZCullingActive =
        frameCold != nullptr && frameWarmOne != nullptr && frameWarmTwo != nullptr && coldSyncOk && warmOneSyncOk &&
        warmTwoSyncOk && !coldTelemetry.usedPreviousFrameHiZForTerrain &&
        coldTelemetry.hizCulledTerrainLeafCount == 0U && warmOneTelemetry.usedPreviousFrameHiZForTerrain &&
        warmOneTelemetry.hizCulledTerrainLeafCount > 0U && warmOneTelemetry.hizCulledFluidMeshletCount > 0U &&
        warmOneTelemetry.totalIndirectDrawCalls >= 1U && warmOneTelemetry.totalIndirectComputeDispatches >= 1U &&
        verifySurfaceImageHasNonBlackFinitePixels(*frameWarmOne);

    const bool warmDeterminismOk =
        warmOneSnapshot.valid && warmTwoSnapshot.valid && (warmOneSnapshot.counters == warmTwoSnapshot.counters) &&
        (warmOneSnapshot.leafPatchNodes.size() == warmTwoSnapshot.leafPatchNodes.size()) &&
        (std::memcmp(warmOneSnapshot.leafPatchNodes.data(), warmTwoSnapshot.leafPatchNodes.data(),
                     warmOneSnapshot.leafPatchNodes.size() * sizeof(glm::vec4)) == 0) &&
        (warmOneTelemetry.hizCulledTerrainLeafCount == warmTwoTelemetry.hizCulledTerrainLeafCount) &&
        (warmOneTelemetry.activeTerrainLeafCount == warmTwoTelemetry.activeTerrainLeafCount);

    // 2. Conservative ridge-peek test: rise smoothly over the ridge crest with warm previous-frame Hi-Z active and
    //    compare against an independent cold (no-Hi-Z) renderer at the exact same peek pose -> zero popped terrain!
    const auto crestLowPose = makeTestSurfaceExplorer(true, 338.0, 0.5 * std::numbers::pi, -0.04, {80.0, 0.0});
    const auto frameCrestSeed = renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, crestLowPose,
                                                          relief, skyLayout, drawOptions, widthPixels, heightPixels);
    const auto crestPeekPose = makeTestSurfaceExplorer(true, 344.0, 0.5 * std::numbers::pi, -0.02, {82.0, 0.0});
    const auto frameWarmPeek = renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, crestPeekPose,
                                                         relief, skyLayout, drawOptions, widthPixels, heightPixels);
    const bool warmPeekUsedHiZ = warmRenderer.gpuDrivenTelemetry().usedPreviousFrameHiZForTerrain;
    const auto frameColdPeek = renderSurfaceAtResolution(graphicsDevice, coldPeekRenderer, skyTextures, crestPeekPose,
                                                         relief, skyLayout, drawOptions, widthPixels, heightPixels);
    const SurfaceFrameComparison peekComparison = (frameWarmPeek && frameColdPeek)
                                                      ? compareSurfaceFrames(*frameWarmPeek, *frameColdPeek, 12.0)
                                                      : SurfaceFrameComparison{};
    const bool conservativePeekOk = frameCrestSeed != nullptr && frameWarmPeek != nullptr && frameColdPeek != nullptr &&
                                    warmPeekUsedHiZ && peekComparison.meanAbsoluteChannelDifference <= 1.0 &&
                                    peekComparison.largeDivergencePixelCount == 0U;

    // 3. Camera-cut / teleport safety test: jump +500 m & flip yaw 180 deg -> previous-frame Hi-Z MUST disable cleanly.
    const auto teleportPose = makeTestSurfaceExplorer(true, 45.0, -0.5 * std::numbers::pi, -0.10, {580.0, 0.0});
    const auto frameWarmTeleport = renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, teleportPose,
                                                             relief, skyLayout, drawOptions, widthPixels, heightPixels);
    const bool teleportSyncOk = warmRenderer.synchronizeGpuDrivenTelemetry();
    const render::world::GpuDrivenSceneTelemetry teleportTelemetry = warmRenderer.gpuDrivenTelemetry();
    const auto frameColdTeleport =
        renderSurfaceAtResolution(graphicsDevice, coldTeleportRenderer, skyTextures, teleportPose, relief, skyLayout,
                                  drawOptions, widthPixels, heightPixels);
    const SurfaceFrameComparison teleportComparison =
        (frameWarmTeleport && frameColdTeleport) ? compareSurfaceFrames(*frameWarmTeleport, *frameColdTeleport, 1.0)
                                                 : SurfaceFrameComparison{};
    const bool cameraCutFallbackOk =
        frameWarmTeleport != nullptr && frameColdTeleport != nullptr && teleportSyncOk &&
        !teleportTelemetry.usedPreviousFrameHiZForTerrain && teleportTelemetry.hizCulledTerrainLeafCount == 0U &&
        teleportComparison.meanAbsoluteChannelDifference <= 1.0 && teleportComparison.largeDivergencePixelCount == 0U;

    // 4. Steady-state CPU draw-encode budget (< 0.5 ms) + single indirect draw for 16 multi-archetype dynamic boulders.
    const auto testDynamicBoulders = buildTestDynamicBoulders(behindRidgePose, gpuMeshletsTestPlanetRadiusMeters);
    render::world::PlanetSurfaceDrawOptions steadyOptions = drawOptions;
    steadyOptions.dynamicVoxels = testDynamicBoulders;
    for (int warmup = 0; warmup < 3; ++warmup) {
        static_cast<void>(renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, behindRidgePose, relief,
                                                    skyLayout, steadyOptions, widthPixels, heightPixels));
    }
    std::array<double, 12U> encodeSamplesMilliseconds{};
    std::uint32_t steadyIndirectDraws = 0U;
    std::uint32_t steadyDirectDraws = 0U;
    bool allSteadyFramesOk = true;
    for (std::size_t sampleIndex = 0U; sampleIndex < encodeSamplesMilliseconds.size(); ++sampleIndex) {
        const auto frame = renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, behindRidgePose, relief,
                                                     skyLayout, steadyOptions, widthPixels, heightPixels);
        if (frame == nullptr) {
            allSteadyFramesOk = false;
            break;
        }
        const auto& telemetry = warmRenderer.gpuDrivenTelemetry();
        encodeSamplesMilliseconds[sampleIndex] = telemetry.cpuDrawEncodeMilliseconds;
        steadyIndirectDraws = telemetry.totalIndirectDrawCalls;
        steadyDirectDraws = telemetry.totalDirectDrawCalls;
    }
    std::sort(encodeSamplesMilliseconds.begin(), encodeSamplesMilliseconds.end());
    const double medianCpuDrawEncodeMilliseconds = encodeSamplesMilliseconds[encodeSamplesMilliseconds.size() / 2U];
    const bool steadyEncodeAndIndirectOk =
        allSteadyFramesOk && medianCpuDrawEncodeMilliseconds < 0.5 && steadyIndirectDraws >= 3U;

    // 5. TSR + Dynamic Resolution Scaling (renderScale < 1.0) + Hi-Z viewport clamping and 1-frame reset on scale
    //    change: switching Native -> 0.75 and 0.75 -> 0.60 MUST disable previous-frame Hi-Z for 1 frame so Hi-Z never
    //    reads unrendered padding texels, then cleanly re-enable Hi-Z on consecutive frames at the same DRS scale.
    render::world::PlanetSurfaceDrawOptions drsOptions = drawOptions;
    drsOptions.temporalSuperResolution = {
        .mode = render::temporalSuperResolution::TemporalResolutionMode::FixedScale,
        .fixedRenderScale = 0.75f,
        .sharpeningStrength = 0.35f,
    };
    const auto frameDrs75Transition =
        renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, behindRidgePose, relief, skyLayout,
                                  drsOptions, widthPixels, heightPixels);
    const bool drs75TransitionSyncOk = warmRenderer.synchronizeGpuDrivenTelemetry();
    const render::world::GpuDrivenSceneTelemetry drs75TransitionTelemetry = warmRenderer.gpuDrivenTelemetry();

    const auto frameDrs75Steady = renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, behindRidgePose,
                                                            relief, skyLayout, drsOptions, widthPixels, heightPixels);
    const bool drs75SteadySyncOk = warmRenderer.synchronizeGpuDrivenTelemetry();
    const render::world::GpuDrivenSceneTelemetry drs75SteadyTelemetry = warmRenderer.gpuDrivenTelemetry();

    drsOptions.temporalSuperResolution.fixedRenderScale = 0.60f;
    const auto frameDrs60Transition =
        renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, behindRidgePose, relief, skyLayout,
                                  drsOptions, widthPixels, heightPixels);
    const bool drs60TransitionSyncOk = warmRenderer.synchronizeGpuDrivenTelemetry();
    const render::world::GpuDrivenSceneTelemetry drs60TransitionTelemetry = warmRenderer.gpuDrivenTelemetry();

    const auto frameDrs60Steady = renderSurfaceAtResolution(graphicsDevice, warmRenderer, skyTextures, behindRidgePose,
                                                            relief, skyLayout, drsOptions, widthPixels, heightPixels);
    const bool drs60SteadySyncOk = warmRenderer.synchronizeGpuDrivenTelemetry();
    const render::world::GpuDrivenSceneTelemetry drs60SteadyTelemetry = warmRenderer.gpuDrivenTelemetry();

    const bool drsHiZInteractionOk =
        frameDrs75Transition != nullptr && frameDrs75Steady != nullptr && frameDrs60Transition != nullptr &&
        frameDrs60Steady != nullptr && drs75TransitionSyncOk && drs75SteadySyncOk && drs60TransitionSyncOk &&
        drs60SteadySyncOk && !drs75TransitionTelemetry.usedPreviousFrameHiZForTerrain &&
        drs75TransitionTelemetry.hizCulledTerrainLeafCount == 0U &&
        drs75SteadyTelemetry.usedPreviousFrameHiZForTerrain && drs75SteadyTelemetry.hizCulledTerrainLeafCount > 0U &&
        !drs60TransitionTelemetry.usedPreviousFrameHiZForTerrain &&
        drs60TransitionTelemetry.hizCulledTerrainLeafCount == 0U &&
        drs60SteadyTelemetry.usedPreviousFrameHiZForTerrain && drs60SteadyTelemetry.hizCulledTerrainLeafCount > 0U &&
        verifySurfaceImageHasNonBlackFinitePixels(*frameDrs75Steady) &&
        verifySurfaceImageHasNonBlackFinitePixels(*frameDrs60Steady);

    warmRenderer.release();
    coldPeekRenderer.release();
    coldTeleportRenderer.release();
    skyTextures.release();

    const bool passed = realHiZCullingActive && warmDeterminismOk && conservativePeekOk && cameraCutFallbackOk &&
                        steadyEncodeAndIndirectOk && drsHiZInteractionOk;
    std::printf("  [gpu-717] gpu-driven-indirect coldLeaves=%u warmLeaves=%u hiZCulledTerrain=%u hiZCulledFluid=%u "
                "warmDet=%d peekDiff=%.4f(div=%zu,peekHiZ=%d) teleportHiZ=%d teleportCulled=%u teleportDiff=%.6f "
                "steadyEncodeP50=%.4fms indirectDraws=%u directDraws=%u drs75=(reset:%d,culled:%u) "
                "drs60=(reset:%d,culled:%u) checks=(%d,%d,%d,%d,%d,%d) pass=%d\n",
                coldTelemetry.activeTerrainLeafCount, warmOneTelemetry.activeTerrainLeafCount,
                warmOneTelemetry.hizCulledTerrainLeafCount, warmOneTelemetry.hizCulledFluidMeshletCount,
                warmDeterminismOk ? 1 : 0, peekComparison.meanAbsoluteChannelDifference,
                peekComparison.largeDivergencePixelCount, warmPeekUsedHiZ ? 1 : 0,
                teleportTelemetry.usedPreviousFrameHiZForTerrain ? 1 : 0, teleportTelemetry.hizCulledTerrainLeafCount,
                teleportComparison.meanAbsoluteChannelDifference, medianCpuDrawEncodeMilliseconds, steadyIndirectDraws,
                steadyDirectDraws, !drs75TransitionTelemetry.usedPreviousFrameHiZForTerrain ? 1 : 0,
                drs75SteadyTelemetry.hizCulledTerrainLeafCount,
                !drs60TransitionTelemetry.usedPreviousFrameHiZForTerrain ? 1 : 0,
                drs60SteadyTelemetry.hizCulledTerrainLeafCount, realHiZCullingActive ? 1 : 0, warmDeterminismOk ? 1 : 0,
                conservativePeekOk ? 1 : 0, cameraCutFallbackOk ? 1 : 0, steadyEncodeAndIndirectOk ? 1 : 0,
                drsHiZInteractionOk ? 1 : 0, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
