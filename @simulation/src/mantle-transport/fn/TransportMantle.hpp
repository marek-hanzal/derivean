#pragma once

#include "counterflow-heat/fn/TransportCounterflowHeat.hpp"
#include "mantle-transport/fn/SettleCirculation.hpp"
#include "plate-transport/fn/PlateTransport.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "thrust-transport/fn/AdvanceUnderthrusts.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] inline bool transportMantle(const SilicateColumnState& columns, const PlanetMaterials& materials,
                                          std::span<const MantleResponse> responses, std::span<const double> rates,
                                          std::span<const double> upperResistance, double seconds,
                                          MantleWorkspace& workspace, MantleFlow* flow) {
    const auto& network = *materials.network;
    const auto& grid = *materials.inventory->grid;
    if (!couplePlateTransport(grid, network, columns, responses, rates, upperResistance, seconds, workspace) ||
        !settleCirculation(network, columns.massKilograms, workspace.plate.coupledRates, seconds, workspace, flow)) {
        return false;
    }
    const auto count = columns.massCounts.size();
    workspace.opening.resize(count);
    for (std::size_t index = 0; index < count; ++index) {
        // readSilicateColumns admits only the single dry end member with
        // zero stored momentum. The overdamped velocity is a transport rate.
        workspace.opening[index].mass = columns.massCounts[index];
        workspace.opening[index].internalEnergy = columns.energyCounts[index];
    }
    return transportCounterflowHeat(network, workspace, flow) &&
           advanceUnderthrusts(grid, network, columns, responses, seconds, workspace, flow);
}

// All coupled withdrawals use the same opening geometry. Publish the moving
// faces only after the final transfer has been settled.
[[nodiscard]] inline bool applyMantleTransport(SilicateColumnState& columns, const PlanetMaterials& materials,
                                               const MantleWorkspace& workspace, MantleFlow* flow) {
    const auto& grid = *materials.inventory->grid;
    const auto count = columns.massCounts.size();
    if (workspace.result.size() != count) {
        return false;
    }
    for (std::size_t index = 0; index < count; ++index) {
        const auto& updated = workspace.result[index];
        if (updated.mass <= 0 || updated.internalEnergy <= 0 ||
            (index < count - 2 * grid.totalCellCount && updated.mass != columns.massCounts[index])) {
            return false;
        }
        columns.massCounts[index] = updated.mass;
        columns.energyCounts[index] = updated.internalEnergy;
    }
    if (flow) {
        flow->openingDynamicSupportMeters.resize(grid.totalCellCount);
        flow->openingUpperSupportMeters.resize(grid.totalCellCount);
        for (std::size_t cell = 0; cell < grid.totalCellCount; ++cell) {
            const auto& exchange = workspace.plate.exchange[cell];
            flow->openingDynamicSupportMeters[cell] = exchange.dynamicSupportMeters;
            flow->openingUpperSupportMeters[cell] = exchange.upperSupportMeters;
        }
        flow->openingHeightsMeters = columns.heightMeters;
        flow->openingBasalDisplacementsMeters = columns.basalDisplacementsMeters;
    }
    return restoreSurfaceColumns(materials, columns);
}

} // namespace derivean::simulation::planet
