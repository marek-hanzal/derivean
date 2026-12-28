#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-daytime-coupling/schema/StratifiedEventTileApplicationKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <array>
#include <cstdint>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Persistent DayTime session state tracking per-event tile application idempotence and per-patch dissolved
// reactive solutes across consecutive live surface ticks for one (sourceRunIdentity, sourceMatterRevision).
struct StratifiedDaytimeSessionState {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::unordered_set<StratifiedEventTileApplicationKey, StratifiedEventTileApplicationKeyHash>
        appliedBolideCraterEvents{};
    std::unordered_map<StratifiedEventTileApplicationKey, double, StratifiedEventTileApplicationKeyHash>
        appliedSeismicWavePeakAccelerations{};
    std::map<surfaceFlowPatch::WorldSurfaceFlowTileKey,
             std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>>
        surfaceFlowDissolvedSolutesByTileKey{};

    void synchronizeSourceRevision(std::uint64_t nextRunIdentity, std::uint64_t nextMatterRevision) noexcept {
        if (sourceRunIdentity != nextRunIdentity || sourceMatterRevision != nextMatterRevision) {
            sourceRunIdentity = nextRunIdentity;
            sourceMatterRevision = nextMatterRevision;
            appliedBolideCraterEvents.clear();
            appliedSeismicWavePeakAccelerations.clear();
            surfaceFlowDissolvedSolutesByTileKey.clear();
        }
    }
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
