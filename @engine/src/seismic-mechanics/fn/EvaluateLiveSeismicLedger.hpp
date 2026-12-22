#pragma once

#include "ballistic-voxels/fn/EvaluateRadiativeVoxelCooling.hpp"
#include "ballistic-voxels/schema/ActiveBallisticVoxel.hpp"
#include "deposited-voxel-grid/fn/CommitDepositedVoxelGrid.hpp"
#include "deposited-voxel-grid/fn/EvaluateDepositedVoxelGrid.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <cstdint>
#include <expected>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <string>

namespace derivean::engine::seismicMechanics {

[[nodiscard]] inline bool hasActiveLiveSeismicEdits(const LiveSeismicLedger* ledger) noexcept {
    return ledger != nullptr &&
           (!ledger->fissures.empty() || !ledger->rockfallCarves.empty() || !ledger->depositedTalusPatches.empty());
}

[[nodiscard]] inline double evaluateFissureEmergentMeltTemperatureKelvin(
    const PersistentSeismicFissureEdit& fissure,
    const liveSurfaceTime::ExactLiveSurfaceTimestamp& currentTimestamp) noexcept {
    if (!fissure.hasEmergentMelt || fissure.meltTransferredToSurfaceFlow ||
        !(fissure.emergentMeltInitialTemperatureKelvin > 0.0)) {
        return 0.0;
    }
    const double elapsedSeconds = std::max(
        0.0, liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(currentTimestamp, fissure.ruptureTimestamp));
    return ballisticVoxels::evaluateRadiativelyCooledTemperatureKelvin(
        fissure.emergentMeltInitialTemperatureKelvin, fissure.ambientFloorTemperatureKelvin,
        fissure.radiativeCoolingRateCoefficient, elapsedSeconds);
}

[[nodiscard]] inline bool anyLiveSeismicFissureVisiblyIncandescent(
    const LiveSeismicLedger* ledger, const liveSurfaceTime::ExactLiveSurfaceTimestamp& currentTimestamp) noexcept {
    if (!hasActiveLiveSeismicEdits(ledger)) {
        return false;
    }
    for (const auto& fissure : ledger->fissures) {
        if (fissure.hasEmergentMelt && evaluateFissureEmergentMeltTemperatureKelvin(fissure, currentTimestamp) >=
                                           fissureVisibleIncandescenceThresholdKelvin) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] bool chartBoundsOverlapLiveSeismicEdits(const LiveSeismicLedger& ledger,
                                                      const surfaceExplorer::SurfaceExplorer& explorer,
                                                      double radiusMeters, glm::dvec2 minimumChartMeters,
                                                      glm::dvec2 maximumChartMeters,
                                                      bool incandescentOnly = false) noexcept;

[[nodiscard]] double computeLiveSeismicVerticalExpansionMeters(const LiveSeismicLedger& ledger,
                                                               const surfaceExplorer::SurfaceExplorer& explorer,
                                                               double radiusMeters, glm::dvec2 minimumChartMeters,
                                                               glm::dvec2 maximumChartMeters) noexcept;

[[nodiscard]] bool applyLiveSeismicLedgerOverlay(const LiveSeismicLedger& ledger, glm::dvec3 surfaceDirection,
                                                 double& elevationMetersInOut, float& surfaceTemperatureKelvinInOut,
                                                 glm::vec3& matteAlbedoRgbInOut,
                                                 bool includeDiscreteRockfallVoxels = true) noexcept;

// Commits a landed rockfall boulder permanently into LiveSeismicLedger::depositedTalusPatches, appending a typed
// TalusDeposition causal event entry into eventBatchOut (when provided) and propagating mandatory append failures.
[[nodiscard]] std::expected<depositedVoxelGrid::DepositedVoxelCommitResult, std::string>
commitLandedRockfallBoulderIntoLedgerWithBatch(LiveSeismicLedger& ledger,
                                               const ballisticVoxels::ActiveBallisticVoxel& boulder,
                                               double planetRadiusMeters,
                                               simulation::history::CausalEventBatch* eventBatchOut,
                                               std::uint64_t runIdentifier = 0U, std::uint32_t sequenceIndex = 0U);

// Commits a landed rockfall boulder permanently into LiveSeismicLedger::depositedTalusPatches.
void commitLandedRockfallBoulderIntoLedger(LiveSeismicLedger& ledger,
                                           const ballisticVoxels::ActiveBallisticVoxel& boulder,
                                           double planetRadiusMeters,
                                           simulation::history::CausalHistoryLedger* historyLedger = nullptr,
                                           std::uint64_t runIdentifier = 0U);

} // namespace derivean::engine::seismicMechanics
