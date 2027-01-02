#include "predictive-streaming/TerrainPredictiveStreamingTests.hpp"

#include "meso-evolution/fn/PlanLiveMesoTileStreaming.hpp"
#include "sparse-sdf/fn/BuildSparseSdfGridUniforms.hpp"
#include "sparse-sdf/fn/SparseSdfBrickPoolOperations.hpp"
#include "spatial-layout/TerrainGridParityHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] bool verifyMesoPredictiveWindowAndEviction() {
    using namespace meso_evolution;
    const engine::predictiveStreaming::PredictiveStreamingMotion stationaryMotion{};
    const LiveMesoTileWindowPlan stationaryPlan =
        planLiveMesoTileWindow({2800.0, 4500.0}, stationaryMotion, 42U, 1U, 99U);
    const bool stationarySplitExact = stationaryPlan.splitEastIndex == 0 && stationaryPlan.splitSouthIndex == 0 &&
                                      stationaryPlan.observerTileEastIndex == 0 &&
                                      stationaryPlan.observerTileSouthIndex == 0;

    engine::predictiveStreaming::PredictiveStreamingMotion fastEastMotion{};
    fastEastMotion.velocityMetersPerSecond = {120.0, 0.0, 0.0};
    fastEastMotion.forwardDirectionUnit = {1.0, 0.0, 0.0};
    fastEastMotion.hasForwardDirection = true;
    const LiveMesoTileWindowPlan fastPlan = planLiveMesoTileWindow({2800.0, 4500.0}, fastEastMotion, 42U, 1U, 99U);

    // At x=2800 m moving +120 m/s East, 2400 m lead reaches 5200 m -> splits early to [0, +20 km] while keeping
    // observer tile (0, 0) safely resident with 2800 m rear coverage (> 2.4x the 1,024 m outer fade).
    const bool fastSplitShiftedAhead = fastPlan.splitEastIndex == 1 && fastPlan.splitSouthIndex == 0 &&
                                       fastPlan.observerTileEastIndex == 0 && fastPlan.observerTileSouthIndex == 0;
    const bool observerTileInWindow =
        std::any_of(fastPlan.desiredKeys.begin(), fastPlan.desiredKeys.end(), [&](const PlanetaryMesoTileKey& key) {
            return key.tileEastIndex == fastPlan.observerTileEastIndex &&
                   key.tileSouthIndex == fastPlan.observerTileSouthIndex;
        });

    // Missing quadrant ranking from tile interior (2800 m, 4500 m): observer tile (0, 0) must be first, directly-ahead
    // forward tile (1, 0) must be second ahead of lateral tile (0, -1).
    std::array<std::uint32_t, 4U> missingQuadrants{0U, 1U, 2U, 3U};
    sortMissingMesoQuadrantsByPredictivePriority(missingQuadrants, fastPlan);
    const bool observerTileFirst = fastPlan.desiredKeys[missingQuadrants[0U]].tileEastIndex == 0 &&
                                   fastPlan.desiredKeys[missingQuadrants[0U]].tileSouthIndex == 0;
    const bool forwardTileSecond = fastPlan.desiredKeys[missingQuadrants[1U]].tileEastIndex == 1 &&
                                   fastPlan.desiredKeys[missingQuadrants[1U]].tileSouthIndex == 0;

    // Eviction: trailing behind-camera tile (-1, 0) must be evicted before forward-adjacent tile (2, 0), even if the
    // trailing tile was touched one frame more recently!
    const std::array<PlanetaryMesoTileKey, 4U> residentKeys{{
        {0, 0, 42U, 1U, 99U},  // desired observer tile
        {1, 0, 42U, 1U, 99U},  // desired forward tile
        {-1, 0, 42U, 1U, 99U}, // trailing behind camera (slot 2)
        {2, 0, 42U, 1U, 99U},  // far ahead along flight path (slot 3)
    }};
    const std::array<bool, 4U> validFlags{true, true, true, true};
    const std::array<std::uint64_t, 4U> lastUsedFrames{10U, 10U, 9U, 8U};
    const std::uint32_t victimSlot =
        selectPredictiveMesoEvictionSlot(residentKeys, validFlags, lastUsedFrames, fastPlan);
    const bool trailingEvictedFirst = (victimSlot == 2U);

    const bool passed = stationarySplitExact && fastSplitShiftedAhead && observerTileInWindow && observerTileFirst &&
                        forwardTileSecond && trailingEvictedFirst;
    std::printf("  [terrain-predictive] meso stationarySplit=(%d,%d) fastSplit=(%d,%d) order=[%u,%u] victimSlot=%u "
                "pass=%d\n",
                stationaryPlan.splitEastIndex, stationaryPlan.splitSouthIndex, fastPlan.splitEastIndex,
                fastPlan.splitSouthIndex, missingQuadrants[0U], missingQuadrants[1U], victimSlot, passed ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifySparseSdfDirectionalBrickStreaming() {
    sparseSdf::ColumnContextClipmapState clipmapState{};
    RowMajorClipmapReferenceState referenceState{};
    populateSyntheticClipmapFixture(clipmapState, referenceState);

    sparseSdf::SparseSdfBrickPoolState poolState{};
    sparseSdf::resetSparseSdfBrickPool(poolState);
    // Warm up Ring 3 flag so progressive budget uses the steady 768-brick budget where directional selection engages!
    poolState.ringThreeWarmedUp = true;

    std::vector<sparseSdf::SparseSdfIndirectionUpdate> indirectionUpdates;
    std::vector<sparseSdf::SparseSdfBrickBakeJob> bakeJobs;

    engine::predictiveStreaming::PredictiveStreamingMotion fastEastMotion{};
    fastEastMotion.velocityMetersPerSecond = {120.0, 0.0, 0.0};
    fastEastMotion.forwardDirectionUnit = {1.0, 0.0, 0.0};
    fastEastMotion.hasForwardDirection = true;

    const glm::vec3 observer{0.0f, 12.0f, 0.0f};
    sparseSdf::planSparseSdfFrameBrickStreaming(poolState, observer, 5.0f, clipmapState, 1U, false, true,
                                                indirectionUpdates, bakeJobs, nullptr, &fastEastMotion);

    std::uint32_t forwardBricksBaked = 0U;
    std::uint32_t behindBricksBaked = 0U;
    for (const sparseSdf::SparseSdfBrickBakeJob& job : bakeJobs) {
        const auto ringIndex = static_cast<std::uint32_t>(job.brickOriginAndRing.w);
        const float brickEdge = sparseSdf::sparseSdfRingConfigurations[ringIndex].brickEdgeMeters;
        const float brickCenterEast = (static_cast<float>(job.brickOriginAndRing.x) + 0.5f) * brickEdge;
        if (brickCenterEast >= observer.x) {
            ++forwardBricksBaked;
        } else {
            ++behindBricksBaked;
        }
    }

    const double forwardSharePercent =
        100.0 * static_cast<double>(forwardBricksBaked) / std::max<double>(forwardBricksBaked + behindBricksBaked, 1.0);
    // Ring 3 origin must shift ahead (+X) relative to symmetric -20.
    const bool ringThreeShiftedAhead = poolState.ringOrigins[3U].x > -20;
    const bool passed = !bakeJobs.empty() && ringThreeShiftedAhead && forwardSharePercent >= 65.0;
    std::printf("  [terrain-predictive] sparse-sdf baked=%zu forward=%u behind=%u forwardShare=%.1f%% ring3OriginX=%d "
                "pass=%d\n",
                bakeJobs.size(), forwardBricksBaked, behindBricksBaked, forwardSharePercent,
                poolState.ringOrigins[3U].x, passed ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifyCollisionBubblePredictiveLeadAndSafety() {
    engine::surfaceExplorer::SurfaceExplorer stationaryExplorer{};
    stationaryExplorer.flying = true;
    stationaryExplorer.altitudeMeters = 20.0;
    stationaryExplorer.yawRadians = 0.5 * 3.14159265358979323846;
    const glm::vec3 observerChartMeters{100.0f, 52.0f, -40.0f};

    const sparseSdf::detail::CollisionBubbleRefreshRequest stationaryRequest =
        sparseSdf::detail::planCollisionBubbleRefreshRequest(stationaryExplorer, nullptr, observerChartMeters,
                                                             6'371'000.0, 1U, 1U, true, false, nullptr);
    const bool stationaryCentered = std::abs(stationaryRequest.centerChartMeters.x - observerChartMeters.x) < 1.0e-5f &&
                                    std::abs(stationaryRequest.centerChartMeters.z - observerChartMeters.z) < 1.0e-5f;

    engine::surfaceExplorer::SurfaceExplorer fastExplorer = stationaryExplorer;
    fastExplorer.lastObservedFlightVelocityMetersPerSecond = {120.0, 0.0};
    fastExplorer.radialVelocityMetersPerSecond = -18.0;
    const sparseSdf::detail::CollisionBubbleRefreshRequest fastRequest =
        sparseSdf::detail::planCollisionBubbleRefreshRequest(fastExplorer, nullptr, observerChartMeters, 6'371'000.0,
                                                             1U, 1U, true, false, nullptr);
    const float horizontalLeadMeters = fastRequest.centerChartMeters.x - observerChartMeters.x;

    // Construct the resulting snapped LocalSignedDistanceCollisionField and verify player feet & head remain strictly
    // inside with full 1.5 m / 1.0 m safety margin!
    constexpr float spacingFloat = static_cast<float>(engine::surfaceExplorer::localCollisionFieldVoxelSpacingMeters);
    const float halfSpanX =
        0.5f * static_cast<float>(engine::surfaceExplorer::localCollisionFieldSamplesX - 1U) * spacingFloat;
    const float halfSpanY =
        0.5f * static_cast<float>(engine::surfaceExplorer::localCollisionFieldSamplesY - 1U) * spacingFloat;
    const float halfSpanZ =
        0.5f * static_cast<float>(engine::surfaceExplorer::localCollisionFieldSamplesZ - 1U) * spacingFloat;
    engine::surfaceExplorer::LocalSignedDistanceCollisionField field{};
    field.originChartMeters = {
        std::floor((fastRequest.centerChartMeters.x - halfSpanX) / spacingFloat) * spacingFloat,
        std::floor((fastRequest.centerChartMeters.y - halfSpanY) / spacingFloat) * spacingFloat,
        std::floor((fastRequest.centerChartMeters.z - halfSpanZ) / spacingFloat) * spacingFloat,
    };
    field.signedDistanceHalfValues.assign(engine::surfaceExplorer::localCollisionFieldTotalSampleCount, 0U);
    field.valid = true;

    const double feetElevationMeters =
        static_cast<double>(observerChartMeters.y) - engine::surfaceExplorer::eyeHeightMeters;
    const glm::dvec3 feetChart{observerChartMeters.x, feetElevationMeters, observerChartMeters.z};
    const glm::dvec3 headChart{observerChartMeters.x,
                               feetElevationMeters + engine::surfaceExplorer::surfacePlayerClearanceMeters,
                               observerChartMeters.z};
    const bool feetAndHeadSafe = field.containsChartPoint(feetChart, 1.5) && field.containsChartPoint(headChart, 1.0);

    // Extreme 2000 m/s spike + NaN safety.
    engine::surfaceExplorer::SurfaceExplorer spikeExplorer = fastExplorer;
    spikeExplorer.lastObservedFlightVelocityMetersPerSecond = {2000.0, std::numeric_limits<double>::quiet_NaN()};
    const sparseSdf::detail::CollisionBubbleRefreshRequest spikeRequest =
        sparseSdf::detail::planCollisionBubbleRefreshRequest(spikeExplorer, nullptr, observerChartMeters, 6'371'000.0,
                                                             1U, 1U, true, false, nullptr);
    const bool spikeFiniteAndBounded = std::isfinite(spikeRequest.centerChartMeters.x) &&
                                       std::isfinite(spikeRequest.centerChartMeters.y) &&
                                       std::isfinite(spikeRequest.centerChartMeters.z) &&
                                       (spikeRequest.centerChartMeters.x - observerChartMeters.x) <= 7.26f;

    const bool passed = stationaryCentered && std::abs(horizontalLeadMeters - 7.25f) < 0.05f && feetAndHeadSafe &&
                        spikeFiniteAndBounded;
    std::printf("  [terrain-predictive] collision-bubble stationaryCentered=%d fastLead=%.2fm feetHeadSafe=%d "
                "spikeSafe=%d pass=%d\n",
                stationaryCentered ? 1 : 0, horizontalLeadMeters, feetAndHeadSafe ? 1 : 0,
                spikeFiniteAndBounded ? 1 : 0, passed ? 1 : 0);
    return passed;
}

} // namespace

bool checkTerrainPredictiveStreamingContracts() {
    const bool mesoOk = verifyMesoPredictiveWindowAndEviction();
    const bool sparseSdfOk = verifySparseSdfDirectionalBrickStreaming();
    const bool collisionBubbleOk = verifyCollisionBubblePredictiveLeadAndSafety();
    return mesoOk && sparseSdfOk && collisionBubbleOk;
}

} // namespace derivean::terrain::test
