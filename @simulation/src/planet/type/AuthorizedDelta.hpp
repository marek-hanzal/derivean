#pragma once

#include "grid/type/GridTags.hpp"

#include <cstdint>
#include <vector>

namespace derivean::planet {

// Typed stub for future conservative fine-to-coarse interventions (Phase 3 groundwater #25
// and persistent player edits): downstream layers submit explicit deltas to the owning layer
// rather than mutating upstream planetary state directly.
enum class AuthorizedDeltaQuantity : uint8_t {
    RockVolumeM3,
    SedimentVolumeM3,
    WaterVolumeM3,
    SaltMassKg,
    ThermalEnergyJ,
};

template <grid::SpatialGridTag TargetTag>
struct AuthorizedCellDelta {
    grid::CellId<TargetTag> cell{};
    AuthorizedDeltaQuantity quantity{AuthorizedDeltaQuantity::WaterVolumeM3};
    double delta{}; // signed extensive change in SI units
};

template <grid::SpatialGridTag TargetTag>
struct AuthorizedDelta {
    uint64_t sourceRevision{};
    double validAtYears{};
    std::vector<AuthorizedCellDelta<TargetTag>> entries;

    [[nodiscard]] double netDelta(AuthorizedDeltaQuantity q) const noexcept {
        double sum = 0.0;
        for (const auto& e : entries)
            if (e.quantity == q) sum += e.delta;
        return sum;
    }
};

} // namespace derivean::planet
