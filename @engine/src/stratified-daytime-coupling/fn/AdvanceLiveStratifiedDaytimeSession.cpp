#include "stratified-daytime-coupling/fn/AdvanceLiveStratifiedDaytimeSession.hpp"

#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/fn/CoupleOverlappingStratifiedTilesWithSurfaceFlow.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveStratifiedTileForcing.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <tuple>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {
namespace {

using namespace derivean::engine::stratifiedContinuum;

[[nodiscard]] bool isTileKeyLess(const StratifiedMatterVolumeTileKey& left,
                                 const StratifiedMatterVolumeTileKey& right) noexcept {
    return std::tie(left.cubeFaceIndex, left.tileIndexEast, left.tileIndexNorth) <
           std::tie(right.cubeFaceIndex, right.tileIndexEast, right.tileIndexNorth);
}

[[nodiscard]] std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> collectOrderedActiveSessionTiles(
    const StratifiedMatterVolumeTileCache& tileCache, const glm::dvec3& observerDirectionUnit,
    double planetRadiusMeters, const surfaceFlowPatch::LocalSurfaceFlowPatch* activeSurfaceFlowPatch) {
    glm::dvec3 sphereEast{1.0, 0.0, 0.0};
    glm::dvec3 sphereNorth{0.0, 0.0, 1.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(observerDirectionUnit, sphereEast, sphereNorth);
    constexpr double minimumNearFieldSearchHalfExtentMeters = 96.0;
    double searchHalfExtentMeters = minimumNearFieldSearchHalfExtentMeters;
    if (activeSurfaceFlowPatch != nullptr && activeSurfaceFlowPatch->gridSideCells > 0U &&
        activeSurfaceFlowPatch->cellSpacingMeters > 0.0) {
        const double patchHalfExtent = 0.5 * static_cast<double>(activeSurfaceFlowPatch->gridSideCells) *
                                       activeSurfaceFlowPatch->cellSpacingMeters;
        searchHalfExtentMeters = std::max(searchHalfExtentMeters, patchHalfExtent + 32.0);
    }

    std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> tiles =
        tileCache.collectResidentTilesOverlappingChartBounds(
            sphereEast, observerDirectionUnit, -sphereNorth, planetRadiusMeters,
            {-searchHalfExtentMeters, -searchHalfExtentMeters}, {searchHalfExtentMeters, searchHalfExtentMeters});

    if (activeSurfaceFlowPatch != nullptr && activeSurfaceFlowPatch->gridSideCells > 0U &&
        activeSurfaceFlowPatch->cellSpacingMeters > 0.0 && activeSurfaceFlowPatch->planetRadiusMeters > 0.0) {
        const double patchHalfExtent = 0.5 * static_cast<double>(activeSurfaceFlowPatch->gridSideCells) *
                                       activeSurfaceFlowPatch->cellSpacingMeters;
        const auto patchTiles = tileCache.collectResidentTilesOverlappingChartBounds(
            activeSurfaceFlowPatch->eastAxisUnit, activeSurfaceFlowPatch->centerDirectionUnit,
            activeSurfaceFlowPatch->southAxisUnit, activeSurfaceFlowPatch->planetRadiusMeters,
            {-patchHalfExtent, -patchHalfExtent}, {patchHalfExtent, patchHalfExtent});
        tiles.insert(tiles.end(), patchTiles.begin(), patchTiles.end());
    }

    std::sort(tiles.begin(), tiles.end(), [](const auto& left, const auto& right) noexcept {
        return isTileKeyLess(left->key, right->key);
    });
    tiles.erase(std::unique(tiles.begin(), tiles.end(),
                            [](const auto& left, const auto& right) noexcept {
                                return left->key == right->key;
                            }),
                tiles.end());
    return tiles;
}

} // namespace

LiveStratifiedDaytimeStepOutcome advanceLiveStratifiedDaytimeSession(StratifiedDaytimeSessionState& sessionState,
                                                                     const LiveStratifiedDaytimeStepInputs& inputs) {
    LiveStratifiedDaytimeStepOutcome outcome{};
    if (inputs.relief == nullptr || !inputs.relief->stratifiedContinuumCache ||
        !std::isfinite(inputs.stepDeltaSeconds) || !(inputs.stepDeltaSeconds > 0.0) ||
        !std::isfinite(inputs.planetRadiusMeters) || !(inputs.planetRadiusMeters > 0.0)) {
        return outcome;
    }

    const double directionLength = glm::length(inputs.observerDirectionUnit);
    if (!std::isfinite(directionLength) || directionLength <= 1.0e-12) {
        return outcome;
    }
    const glm::dvec3 observerUnit = inputs.observerDirectionUnit / directionLength;

    sessionState.synchronizeSourceRevision(inputs.relief->sourceRunIdentity, inputs.relief->sourceMatterRevision);

    if (inputs.ensureNearFieldTiles) {
        static_cast<void>(ensureNearFieldStratifiedMatterVolumeTiles(inputs.relief, observerUnit,
                                                                     inputs.planetRadiusMeters, inputs.workQueue));
    }

    auto& tileCache = *inputs.relief->stratifiedContinuumCache;
    if (!tileCache.hasAnyResidentActiveTile()) {
        return outcome;
    }

    const std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> orderedTiles =
        collectOrderedActiveSessionTiles(tileCache, observerUnit, inputs.planetRadiusMeters,
                                         inputs.activeSurfaceFlowPatch);
    if (orderedTiles.empty()) {
        return outcome;
    }

    const bool hasCoupledSurfaceFlow = inputs.activeSurfaceFlowPatch != nullptr &&
                                       inputs.activeSurfaceFlowPatch->sharedGraph != nullptr &&
                                       !inputs.activeSurfaceFlowPatch->state.cells.empty();
    std::vector<StratifiedDaytimeStepParameters> perTileParameters;
    perTileParameters.reserve(orderedTiles.size());
    std::vector<detail::PendingTileEventApplications> pendingApplicationsByTile(orderedTiles.size());
    for (std::size_t tileIndex = 0U; tileIndex < orderedTiles.size(); ++tileIndex) {
        perTileParameters.push_back(detail::buildLiveTileDaytimeStepParameters(*orderedTiles[tileIndex], inputs,
                                                                               sessionState, hasCoupledSurfaceFlow,
                                                                               pendingApplicationsByTile[tileIndex]));
    }

    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>>* persistentSolutes = nullptr;
    if (hasCoupledSurfaceFlow) {
        auto& soluteBuffer = sessionState.surfaceFlowDissolvedSolutesByTileKey[inputs.activeSurfaceFlowPatch->tileKey];
        if (soluteBuffer.size() != inputs.activeSurfaceFlowPatch->state.cells.size()) {
            soluteBuffer.assign(inputs.activeSurfaceFlowPatch->state.cells.size(),
                                std::array<double, maximumReactiveSoluteSpeciesCount>{});
        }
        persistentSolutes = &soluteBuffer;
    }

    std::vector<std::uint8_t> tileStepAcceptedFlags{};
    outcome = coupleOverlappingStratifiedTilesWithSurfaceFlow(
        tileCache, orderedTiles, perTileParameters, inputs.activeSurfaceFlowPatch, persistentSolutes,
        inputs.stepDeltaSeconds, inputs.advanceSurfaceFlowHydrodynamics, inputs.surfaceFlowSubstepCount,
        inputs.workQueue, &tileStepAcceptedFlags);

    for (std::size_t tileIndex = 0U; tileIndex < orderedTiles.size(); ++tileIndex) {
        if (tileIndex >= tileStepAcceptedFlags.size() || tileStepAcceptedFlags[tileIndex] == 0U) {
            continue;
        }
        const auto& pending = pendingApplicationsByTile[tileIndex];
        for (const auto& bolideKey : pending.bolideCraterKeys) {
            if (sessionState.appliedBolideCraterEvents.insert(bolideKey).second) {
                ++outcome.newlyAppliedBolideCraterCount;
            }
        }
        for (const auto& [seismicKey, peakAcceleration] : pending.seismicWavePeakAccelerations) {
            auto& recordedPeak = sessionState.appliedSeismicWavePeakAccelerations[seismicKey];
            if (peakAcceleration > recordedPeak) {
                recordedPeak = peakAcceleration;
                ++outcome.newlyAppliedSeismicWaveCount;
            }
        }
    }

    return outcome;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
