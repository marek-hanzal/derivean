#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"

#include <algorithm>

namespace derivean::engine::seismicMechanics {

bool chartBoundsOverlapLiveSeismicEdits(const LiveSeismicLedger& ledger,
                                        const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                        glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters,
                                        bool incandescentOnly) noexcept {
    const double minimumInvalidationKelvin =
        fissureVisibleIncandescenceThresholdKelvin - fissureThermalInvalidationHysteresisKelvin;
    for (const auto& fissure : ledger.fissures) {
        if (incandescentOnly && (!fissure.hasEmergentMelt ||
                                 evaluateFissureEmergentMeltTemperatureKelvin(fissure, ledger.currentTimestamp) <
                                     minimumInvalidationKelvin)) {
            continue;
        }
        if (depositedVoxelGrid::chartBoundsOverlapSphericalCap(explorer, radiusMeters, fissure.boundingCenterDirection,
                                                               fissure.boundingRadiusMeters, minimumChartMeters,
                                                               maximumChartMeters)) {
            return true;
        }
    }
    if (incandescentOnly) {
        return false;
    }
    for (const auto& carve : ledger.rockfallCarves) {
        if (!carve.columns.empty() && depositedVoxelGrid::chartBoundsOverlapSphericalCap(
                                          explorer, radiusMeters, carve.boundingCenterDirection,
                                          carve.boundingRadiusMeters, minimumChartMeters, maximumChartMeters)) {
            return true;
        }
    }
    for (const auto& talusPatch : ledger.depositedTalusPatches) {
        if (depositedVoxelGrid::chartBoundsOverlapDepositedPatch(talusPatch, ledger.currentTimestamp, explorer,
                                                                 radiusMeters, minimumChartMeters, maximumChartMeters,
                                                                 false)) {
            return true;
        }
    }
    return false;
}

double computeLiveSeismicVerticalExpansionMeters(const LiveSeismicLedger& ledger,
                                                 const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                                 glm::dvec2 minimumChartMeters,
                                                 glm::dvec2 maximumChartMeters) noexcept {
    double maximumExpansionMeters = 0.0;
    for (const auto& fissure : ledger.fissures) {
        if (depositedVoxelGrid::chartBoundsOverlapSphericalCap(explorer, radiusMeters, fissure.boundingCenterDirection,
                                                               fissure.boundingRadiusMeters, minimumChartMeters,
                                                               maximumChartMeters)) {
            maximumExpansionMeters = std::max(maximumExpansionMeters, fissure.maximumDepthMeters + 1.5);
        }
    }
    for (const auto& carve : ledger.rockfallCarves) {
        if (depositedVoxelGrid::chartBoundsOverlapSphericalCap(explorer, radiusMeters, carve.boundingCenterDirection,
                                                               carve.boundingRadiusMeters, minimumChartMeters,
                                                               maximumChartMeters)) {
            maximumExpansionMeters =
                std::max(maximumExpansionMeters, static_cast<double>(carve.maximumRemovedHeightMeters) + 1.0);
        }
    }
    for (const auto& talusPatch : ledger.depositedTalusPatches) {
        if (depositedVoxelGrid::chartBoundsOverlapDepositedPatch(talusPatch, ledger.currentTimestamp, explorer,
                                                                 radiusMeters, minimumChartMeters, maximumChartMeters,
                                                                 false)) {
            maximumExpansionMeters =
                std::max(maximumExpansionMeters, static_cast<double>(talusPatch.maximumAddedHeightMeters) + 1.0);
        }
    }
    return maximumExpansionMeters;
}

std::expected<depositedVoxelGrid::DepositedVoxelCommitResult, std::string>
commitLandedRockfallBoulderIntoLedgerWithBatch(LiveSeismicLedger& ledger,
                                               const ballisticVoxels::ActiveBallisticVoxel& boulder,
                                               double planetRadiusMeters,
                                               simulation::history::CausalEventBatch* eventBatchOut,
                                               std::uint64_t runIdentifier, std::uint32_t sequenceIndex) {
    return depositedVoxelGrid::commitLandedVoxelIntoDepositedPatchChannelWithBatch(
        ledger.depositedTalusPatches, boulder, planetRadiusMeters, eventBatchOut, runIdentifier,
        simulation::history::HistoryDomainKind::SeismicMechanics,
        simulation::history::HistoryEventKind::TalusDeposition, sequenceIndex);
}

void commitLandedRockfallBoulderIntoLedger(LiveSeismicLedger& ledger,
                                           const ballisticVoxels::ActiveBallisticVoxel& boulder,
                                           double planetRadiusMeters,
                                           simulation::history::CausalHistoryLedger* historyLedger,
                                           std::uint64_t runIdentifier) {
    depositedVoxelGrid::commitLandedVoxelIntoDepositedPatchChannel(
        ledger.depositedTalusPatches, boulder, planetRadiusMeters, historyLedger, runIdentifier,
        simulation::history::HistoryDomainKind::SeismicMechanics,
        simulation::history::HistoryEventKind::TalusDeposition);
}

} // namespace derivean::engine::seismicMechanics
