#pragma once

#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-magma/schema/MagmaOutlet.hpp"

#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::planet {

// Read the wall without changing the bulk balances or their geometric projection.
// In a long interval the old liquid usually freezes completely, leaving no exclusions.
[[nodiscard]] inline std::optional<std::vector<world::MagmaAmount>> surfaceHostStocks(
    const SilicateColumnState& columns, std::span<const world::MagmaOutlet> outlets) {
    std::vector<world::MagmaAmount> hosts;
    const auto width = columns.heightMeters.size();
    if (columns.massCounts.size() < width || columns.energyCounts.size() != columns.massCounts.size()) {
        return {};
    }
    if (outlets.empty()) {
        return hosts;
    }
    hosts.reserve(width);
    for (auto index = columns.massCounts.size() - width; index < columns.massCounts.size(); ++index) {
        hosts.push_back({columns.massCounts[index], columns.energyCounts[index]});
    }
    for (const auto& outlet : outlets) {
        if (outlet.cellIndex >= width || outlet.liquid.mass <= 0 || outlet.liquid.internalEnergy <= 0) {
            return {};
        }
        auto& host = hosts[outlet.cellIndex];
        if (host.mass <= outlet.liquid.mass || host.internalEnergy <= outlet.liquid.internalEnergy) {
            return {};
        }
        host.mass -= outlet.liquid.mass;
        host.internalEnergy -= outlet.liquid.internalEnergy;
    }
    return hosts;
}

[[nodiscard]] inline double hostSpecificEnergy(const SilicateColumnState& columns,
                                               std::span<const world::MagmaAmount> hosts, std::size_t cell) {
    if (!hosts.empty()) {
        return world::specificEnergyJoulesPerKilogram(hosts[cell].internalEnergy, hosts[cell].mass);
    }
    const auto index = columns.massCounts.size() - columns.heightMeters.size() + cell;
    return world::specificEnergyJoulesPerKilogram(columns.energyCounts[index], columns.massCounts[index]);
}

} // namespace derivean::simulation::planet
