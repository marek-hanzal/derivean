#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-daytime-coupling/schema/LiveStratifiedDaytimeStepInputs.hpp"
#include "stratified-daytime-coupling/schema/RecordedDaytimeQuantumEntry.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeSessionState.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeStepParameters.hpp"
#include "stratified-daytime-coupling/schema/StratifiedEventTileApplicationKey.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

struct PendingTileEventApplications {
    std::vector<StratifiedEventTileApplicationKey> bolideCraterKeys{};
    std::vector<std::pair<StratifiedEventTileApplicationKey, double>> seismicWavePeakAccelerations{};
};

struct TileEventApplicationOverlay {
    std::unordered_set<StratifiedEventTileApplicationKey, StratifiedEventTileApplicationKeyHash>
        appliedBolideCraterEvents{};
    std::unordered_map<StratifiedEventTileApplicationKey, double, StratifiedEventTileApplicationKeyHash>
        appliedSeismicWavePeakAccelerations{};
};

[[nodiscard]] RecordedDaytimeQuantumEntry captureRecordedDaytimeQuantumEntry(
    std::uint64_t quantumIndex, double effectivePhysicalEndSeconds, const LiveStratifiedDaytimeStepInputs& inputs);

[[nodiscard]] StratifiedDaytimeStepParameters buildRecordedQuantumTileDaytimeStepParameters(
    const stratifiedContinuum::StratifiedMatterVolumeTile& tile, const surfaceExplorer::SurfaceRelief* relief,
    const RecordedDaytimeQuantumEntry& recordedQuantum, const StratifiedDaytimeSessionState& sessionState,
    bool hasCoupledSurfaceFlow, core::WorkQueue* workQueue, const TileEventApplicationOverlay* localOverlay,
    PendingTileEventApplications& pendingApplicationsOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
