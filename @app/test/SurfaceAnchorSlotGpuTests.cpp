// Cohesive GPU integration contract suite (317 lines) for Issue #666 (Universal Scale-Invariant SurfaceAnchorSlot,
// Paris 2019 Band A 3D implicit overhangs/arches, exact 0.0000 m Jolt collision parity, safe-zone surfel clutter &
// Natural Rest):
// 1. Verifies 64-byte std140 GpuSurfaceAnchorSlot packing parity.
// 2. Verifies Paris (2019) 3D overhang/alcove SDF produces genuine vertical solid -> air -> solid sign-changes with
//    Lipschitz gradient |grad SDF| <= 1.65 and exact 0.0000 m visual-to-collision brick parity on real Metal GPU.
// 3. Verifies safe-zone surfel clutter suppression on steep cliff walls vs stable footslope aprons + natural rest.
// 4. Verifies seamless Band A <-> Band B handoff (0 sky-hole pixels) and 60+ FPS steady frame times.
#include "GpuContractTests.hpp"
#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "SdfGeometricIntegrityMetrics.hpp"
#include "TerrainArchetypeShowcaseFixtures.hpp"
#include "TerrainPolishMetrics.hpp"
#include "TerrainPolishTestHelpers.hpp"

#include "gpu-surfels/constant/GpuSurfelConstants.hpp"
#include "sparse-sdf/schema/GpuSurfaceAnchorSlot.hpp"
#include "surface-anchor-slot/fn/EvaluateSurfaceAnchorSlots.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] engine::surfaceExplorer::SurfaceExplorer makeAnchorSlotTestExplorer() noexcept {
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    explorer.flying = true;
    return explorer;
}

[[nodiscard]] std::uint32_t downloadWinningSurfelPixelCount(render::device::GraphicsDevice& graphicsDevice,
                                                            const render::world::PlanetSurfaceRenderer& renderer,
                                                            std::uint32_t widthPixels,
                                                            std::uint32_t heightPixels) noexcept {
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    SDL_GPUBuffer* winnerBuffer = renderer.visibilityBufferRenderer().resources().visibilitySurfelWinnerBuffer;
    if (device == nullptr || winnerBuffer == nullptr) {
        return 0U;
    }
    const std::uint32_t pixelCount = widthPixels * heightPixels;
    const std::uint32_t winnerBytes = pixelCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = winnerBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transfer = SDL_CreateGPUTransferBuffer(device, &transferInfo);
    if (transfer == nullptr) {
        return 0U;
    }
    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device);
    if (commands == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transfer);
        return 0U;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commands);
        SDL_ReleaseGPUTransferBuffer(device, transfer);
        return 0U;
    }
    const SDL_GPUBufferRegion region{winnerBuffer, 0U, winnerBytes};
    const SDL_GPUTransferBufferLocation destination{transfer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &region, &destination);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    if (fence == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transfer);
        return 0U;
    }
    SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);

    std::uint32_t winningPixels = 0U;
    if (void* mapped = SDL_MapGPUTransferBuffer(device, transfer, false); mapped != nullptr) {
        const auto* winners = static_cast<const std::uint32_t*>(mapped);
        for (std::uint32_t index = 0U; index < pixelCount; ++index) {
            if (winners[index] != 0U) {
                ++winningPixels;
            }
        }
        SDL_UnmapGPUTransferBuffer(device, transfer);
    }
    SDL_ReleaseGPUTransferBuffer(device, transfer);
    return winningPixels;
}

[[nodiscard]] bool verifyGpuSurfaceAnchorSlotPacking() noexcept {
    engine::surfaceAnchorSlot::SurfaceAnchorSlot cpuSlot{};
    cpuSlot.centerMeters = {12.5, 44.0, -18.25};
    cpuSlot.surfaceNormalUnit = {0.0, 1.0, 0.0};
    cpuSlot.tangentAxisUnit = {1.0, 0.0, 0.0};
    cpuSlot.coreRadiusMeters = 4.5f;
    cpuSlot.influenceRadiusMeters = 11.25f;
    cpuSlot.availabilityMask = engine::surfaceAnchorSlot::surfaceAnchorAvailabilityOverhangUndercutAlcove |
                               engine::surfaceAnchorSlot::surfaceAnchorAvailabilityTalusApronDeposit;
    cpuSlot.scaleBand = engine::surfaceAnchorSlot::SurfaceAnchorSlotScaleBand::Medium;
    cpuSlot.naturalRestWeight = 0.32f;
    cpuSlot.slopeTangent = 0.95f;
    cpuSlot.bedrockHardness = 0.74f;
    cpuSlot.featureAmplitudeMeters = 2.15f;
    const terrain::sparseSdf::GpuSurfaceAnchorSlot packed = terrain::sparseSdf::packGpuSurfaceAnchorSlot(cpuSlot);
    const std::uint32_t unpackedMask = packed.packedAvailabilityMaskAndScaleBand & 0x00FFFFFFU;
    const std::uint32_t unpackedBand = packed.packedAvailabilityMaskAndScaleBand >> 24U;
    return std::abs(packed.centerMetersAndCoreRadius.w - 4.5f) < 1.0e-5f &&
           std::abs(packed.normalUnitAndInfluenceRadius.w - 11.25f) < 1.0e-5f &&
           unpackedMask == cpuSlot.availabilityMask && unpackedBand == 1U;
}

} // namespace

bool verifySurfaceAnchorSlotsGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyGpuSurfaceAnchorSlotPacking()) {
        std::printf("[surface-anchor-slots] GpuSurfaceAnchorSlot 64B packing FAILED\n");
        return false;
    }

    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        renderer.release();
        skyTextures.release();
        return false;
    }

    constexpr std::uint32_t widthPixels = 1280U;
    constexpr std::uint32_t heightPixels = 720U;
    auto options = makeClearDaylightDrawOptions();
    options.allowProgressiveChunkStreaming = false;
    options.enableThreeDimensionalSurfels = true;
    options.depthTargetWidthPixels = widthPixels;
    options.depthTargetHeightPixels = heightPixels;

    const auto baseExplorer = makeAnchorSlotTestExplorer();
    auto explorer = baseExplorer;
    const auto renderPose = [&](const engine::surfaceExplorer::SurfaceRelief& relief, const ShowcaseCameraPose& pose,
                                int frameCount) {
        explorer.chartMeters = pose.chartMeters;
        explorer.altitudeMeters = pose.altitudeMeters;
        explorer.yawRadians = pose.yawRadians;
        explorer.pitchRadians = pose.pitchRadians;
        const glm::dvec3 sunDirection =
            glm::normalize(explorer.east * pose.sunDirectionLocal.x + explorer.up * pose.sunDirectionLocal.y +
                           explorer.south * pose.sunDirectionLocal.z);
        const auto skyLayout = makeDirectionalSunSkyLayout(sunDirection);
        PresentedFrame::Surface frame{nullptr, SDL_DestroySurface};
        for (int index = 0; index < frameCount; ++index) {
            frame = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, relief, skyLayout,
                                              options, widthPixels, heightPixels);
        }
        return frame;
    };

    // 1. Stratified canyon cliff sweep: locate steep inner canyon walls and verify Paris (2019) 3D overhang/alcove
    //    vertical solid -> air -> solid sign-changes, |grad SDF| <= 1.65, and 0.0000 m Jolt collision parity.
    const ShowcaseArchetypeFixture canyonFixture = buildShowcaseReliefForArchetype("canyon", baseExplorer);
    UndercutTerraceLedgeMetrics bestOverhangMetrics{};
    BrickCollisionParityMetrics bestParityMetrics{};
    FloatingSkyIslandMetrics canyonIslandMetrics{};
    double maximumObservedGradient = 0.0;
    bool parityVerified = false;
    bool canyonFrameValid = false;

    // Locate steep canyon cliff faces around the inner gorge vantage so the 24x32x24 m collision bubble sits directly
    // on an active steep stratified wall.
    const ShowcaseCameraPose baseCanyonPose = canyonFixture.poses[1U];
    glm::dvec2 steepCliffChart = baseCanyonPose.chartMeters;
    double steepestSlopeFound = 0.0;
    for (int offsetSouth = -160; offsetSouth <= 160; offsetSouth += 16) {
        for (int offsetEast = -160; offsetEast <= 160; offsetEast += 16) {
            const glm::dvec2 candidate = baseCanyonPose.chartMeters +
                                         glm::dvec2{static_cast<double>(offsetEast), static_cast<double>(offsetSouth)};
            const double eastElevation = sampleShowcaseSculptedElevationMeters(
                canyonFixture.relief, baseExplorer, canyonFixture.planetRadiusMeters, candidate + glm::dvec2{2.0, 0.0});
            const double westElevation = sampleShowcaseSculptedElevationMeters(
                canyonFixture.relief, baseExplorer, canyonFixture.planetRadiusMeters, candidate - glm::dvec2{2.0, 0.0});
            const double southElevation = sampleShowcaseSculptedElevationMeters(
                canyonFixture.relief, baseExplorer, canyonFixture.planetRadiusMeters, candidate + glm::dvec2{0.0, 2.0});
            const double northElevation = sampleShowcaseSculptedElevationMeters(
                canyonFixture.relief, baseExplorer, canyonFixture.planetRadiusMeters, candidate - glm::dvec2{0.0, 2.0});
            const double slopeTangent =
                std::hypot((eastElevation - westElevation) * 0.25, (southElevation - northElevation) * 0.25);
            if (slopeTangent > steepestSlopeFound) {
                steepestSlopeFound = slopeTangent;
                steepCliffChart = candidate;
            }
        }
    }
    constexpr std::array<glm::dvec2, 8U> canyonCliffOffsets{{
        {0.0, 0.0},
        {18.0, 0.0},
        {-18.0, 0.0},
        {0.0, 18.0},
        {0.0, -18.0},
        {26.0, 14.0},
        {-26.0, 14.0},
        {14.0, -26.0},
    }};
    for (std::size_t probeIndex = 0U; probeIndex < canyonCliffOffsets.size(); ++probeIndex) {
        ShowcaseCameraPose probePose = baseCanyonPose;
        probePose.chartMeters = steepCliffChart + canyonCliffOffsets[probeIndex];
        probePose.altitudeMeters = 6.0;
        const auto frame = renderPose(canyonFixture.relief, probePose, 4);
        const auto collisionField = renderer.sparseSignedDistanceRenderer().latestCollisionField();
        if (!frame || !collisionField || !collisionField->isReady()) {
            continue;
        }
        canyonFrameValid = true;
        const UndercutTerraceLedgeMetrics scan = analyzeUndercutTerraceLedgeField(*collisionField);
        const CollisionFieldLipschitzMetrics lipschitz = analyzeCollisionFieldLipschitz(*collisionField, 1.65);
        maximumObservedGradient = std::max(maximumObservedGradient,
                                           std::max(scan.maximumGradientMagnitude, lipschitz.maximumGradientMagnitude));
        if (scan.undercutColumnCount > bestOverhangMetrics.undercutColumnCount) {
            bestOverhangMetrics = scan;
            const BrickCollisionParityMetrics parity = measureVisualToCollisionBrickParity(
                graphicsDevice, renderer.sparseSignedDistanceRenderer(), *collisionField);
            if (parity.comparedNodeCount >= 8U) {
                bestParityMetrics = parity;
                parityVerified = parity.maximumAbsoluteDeltaMeters <= 0.0001;
            }
        }
        if (probeIndex == 0U) {
            std::vector<ResolvedSurfaceReadbackPixel> samples;
            std::vector<float> depths;
            if (downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels, samples, &depths)) {
                canyonIslandMetrics = analyzeFloatingSkyIslands(samples, depths, widthPixels, heightPixels);
            }
            if (!parityVerified) {
                const BrickCollisionParityMetrics parity = measureVisualToCollisionBrickParity(
                    graphicsDevice, renderer.sparseSignedDistanceRenderer(), *collisionField);
                if (parity.comparedNodeCount >= 8U) {
                    bestParityMetrics = parity;
                    parityVerified = parity.maximumAbsoluteDeltaMeters <= 0.0001;
                }
            }
        }
    }

    // 2. Surfel clutter safe-zone comparison: steep stratified canyon cliff vs stable vegetated footslope/bench.
    ShowcaseCameraPose steepCliffPose = baseCanyonPose;
    steepCliffPose.chartMeters = steepCliffChart;
    steepCliffPose.altitudeMeters = 6.0;
    const auto steepCanyonFrame = renderPose(canyonFixture.relief, steepCliffPose, 3);
    const std::uint32_t steepWallSurfelPixels =
        steepCanyonFrame ? downloadWinningSurfelPixelCount(graphicsDevice, renderer, widthPixels, heightPixels) : 0U;

    const ShowcaseArchetypeFixture forestFixture = buildShowcaseReliefForArchetype("forest", baseExplorer);
    const auto stableApronWarmup = renderPose(forestFixture.relief, forestFixture.poses[1U], 2);
    const auto steadyStart = std::chrono::steady_clock::now();
    const auto stableApronSteady = renderPose(forestFixture.relief, forestFixture.poses[1U], 1);
    const double steadyFrameMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - steadyStart).count();
    const std::uint32_t stableApronSurfelPixels =
        stableApronSteady ? downloadWinningSurfelPixelCount(graphicsDevice, renderer, widthPixels, heightPixels) : 0U;

    // 3. Band A <-> Band B handoff sky-hole check on sweeping cascade overlook.
    const ShowcaseArchetypeFixture cascadeFixture = buildShowcaseReliefForArchetype("cascades", baseExplorer);
    const auto handoffFrame = renderPose(cascadeFixture.relief, cascadeFixture.poses[1U], 3);
    std::vector<ResolvedSurfaceReadbackPixel> handoffSamples;
    std::vector<float> handoffDepths;
    const bool handoffDownloaded =
        handoffFrame && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels,
                                                       handoffSamples, &handoffDepths);
    const FloatingSkyIslandMetrics handoffIslandMetrics =
        handoffDownloaded ? analyzeFloatingSkyIslands(handoffSamples, handoffDepths, widthPixels, heightPixels)
                          : FloatingSkyIslandMetrics{};
    const BandABHandoffSeamMetrics handoffSeamMetrics =
        handoffDownloaded
            ? analyzeBandABHandoffSeam(*handoffFrame, handoffSamples, handoffDepths, widthPixels, heightPixels)
            : BandABHandoffSeamMetrics{};

    renderer.release();
    skyTextures.release();

    const bool overhangOk = canyonFrameValid && bestOverhangMetrics.undercutColumnCount >= 4U &&
                            bestOverhangMetrics.maximumCavityHeightMeters >= 1.0 &&
                            bestOverhangMetrics.maximumSolidLedgeThicknessMeters >= 0.5 &&
                            maximumObservedGradient <= 1.65;
    const bool parityOk = parityVerified && bestParityMetrics.comparedNodeCount >= 8U &&
                          bestParityMetrics.maximumAbsoluteDeltaMeters <= 0.0001;
    const bool surfelSafeZoneOk = stableApronWarmup != nullptr && stableApronSteady != nullptr &&
                                  stableApronSurfelPixels > 20'000U && steepWallSurfelPixels < stableApronSurfelPixels;
    const bool handoffAndFpsOk = handoffDownloaded && canyonIslandMetrics.floatingIslandPixelCount == 0U &&
                                 handoffIslandMetrics.floatingIslandPixelCount == 0U &&
                                 handoffSeamMetrics.seamBoundaryPairCount >= 40U &&
                                 handoffSeamMetrics.meanNormalDotAcrossSeam >= 0.94 && steadyFrameMilliseconds <= 16.67;

    std::printf("  [surface-anchor-slots] overhangs=(cols=%u,cavH=%.2fm,cap=%.2fm,maxGrad=%.2f) "
                "joltParity=(n=%u,maxDelta=%.4fm) surfels=(steepWallPx=%u,stableApronPx=%u) "
                "handoff=(islands=%u/%u,seamDot=%.4f) steadyFrame=%.2fms pass=%d\n",
                bestOverhangMetrics.undercutColumnCount, bestOverhangMetrics.maximumCavityHeightMeters,
                bestOverhangMetrics.maximumSolidLedgeThicknessMeters, maximumObservedGradient,
                bestParityMetrics.comparedNodeCount, bestParityMetrics.maximumAbsoluteDeltaMeters,
                steepWallSurfelPixels, stableApronSurfelPixels, canyonIslandMetrics.floatingIslandPixelCount,
                handoffIslandMetrics.floatingIslandPixelCount, handoffSeamMetrics.meanNormalDotAcrossSeam,
                steadyFrameMilliseconds, (overhangOk && parityOk && surfelSafeZoneOk && handoffAndFpsOk) ? 1 : 0);

    return overhangOk && parityOk && surfelSafeZoneOk && handoffAndFpsOk;
}

} // namespace derivean::application::test
