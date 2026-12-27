#pragma once

#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"

#include <cstdint>

namespace derivean::render::world::detail {

struct ClipmapLiveLedgerChanges {
    bool bolideLedgerChanged = false;
    bool bolideThermalChanged = false;
    bool seismicLedgerChanged = false;
    bool seismicThermalChanged = false;

    [[nodiscard]] bool anyLedgerChanged() const noexcept {
        return bolideLedgerChanged || seismicLedgerChanged;
    }
};

// Diffs active live bolide and live seismic ledger/thermal bucket revisions against clipmap tracking state and updates
// the stored revisions atomically.
[[nodiscard]] inline ClipmapLiveLedgerChanges evaluateAndRecordClipmapLiveLedgerChanges(
    SurfaceClipmapTrackingState& tracking, const engine::surfaceBolides::LiveBolideCraterLedger* activeLiveBolides,
    const engine::seismicMechanics::LiveSeismicLedger* activeLiveSeismicEdits) noexcept {
    ClipmapLiveLedgerChanges changes{};

    const bool liveBolidePresenceChanged = tracking.hadActiveLiveBolides != (activeLiveBolides != nullptr);
    const std::uint64_t currentLiveBolideLedgerRevision =
        activeLiveBolides != nullptr ? activeLiveBolides->ledgerRevision : 0U;
    const std::uint64_t currentLiveBolideThermalRevision =
        activeLiveBolides != nullptr ? activeLiveBolides->thermalBucketRevision : 0U;
    changes.bolideLedgerChanged =
        liveBolidePresenceChanged ||
        (activeLiveBolides != nullptr && currentLiveBolideLedgerRevision != tracking.lastLiveBolideLedgerRevision);
    changes.bolideThermalChanged =
        activeLiveBolides != nullptr && currentLiveBolideThermalRevision != tracking.lastLiveBolideThermalRevision;
    tracking.hadActiveLiveBolides = (activeLiveBolides != nullptr);
    tracking.lastLiveBolideLedgerRevision = currentLiveBolideLedgerRevision;
    tracking.lastLiveBolideThermalRevision = currentLiveBolideThermalRevision;

    const bool liveSeismicPresenceChanged = tracking.hadActiveLiveSeismicEdits != (activeLiveSeismicEdits != nullptr);
    const std::uint64_t currentLiveSeismicLedgerRevision =
        activeLiveSeismicEdits != nullptr ? activeLiveSeismicEdits->ledgerRevision : 0U;
    const std::uint64_t currentLiveSeismicThermalRevision =
        activeLiveSeismicEdits != nullptr ? activeLiveSeismicEdits->thermalBucketRevision : 0U;
    changes.seismicLedgerChanged =
        liveSeismicPresenceChanged || (activeLiveSeismicEdits != nullptr &&
                                       currentLiveSeismicLedgerRevision != tracking.lastLiveSeismicLedgerRevision);
    changes.seismicThermalChanged = activeLiveSeismicEdits != nullptr &&
                                    currentLiveSeismicThermalRevision != tracking.lastLiveSeismicThermalRevision;
    tracking.hadActiveLiveSeismicEdits = (activeLiveSeismicEdits != nullptr);
    tracking.lastLiveSeismicLedgerRevision = currentLiveSeismicLedgerRevision;
    tracking.lastLiveSeismicThermalRevision = currentLiveSeismicThermalRevision;

    return changes;
}

} // namespace derivean::render::world::detail
