#pragma once

#include "mantle-transport/fn/SettleCirculation.hpp"
#include "plate-transport/fn/PlateTransport.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-flux/fn/UniformTransport.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] inline bool transportMantle(SilicateColumnState& columns, const PlanetMaterials& materials,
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
    if (!world::transportUniformStocks(network.faces, workspace.faceMassCounts, workspace.opening, workspace.result,
                                       flow ? &flow->transfers : nullptr)) {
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
        for (std::size_t cell = 0; cell < grid.totalCellCount; ++cell) {
            flow->openingDynamicSupportMeters[cell] =
                columns.heightMeters[cell] - workspace.plate.exchange[cell].excessHeadMeters;
        }
        flow->openingHeightsMeters = columns.heightMeters;
        flow->openingBasalDisplacementsMeters = columns.basalDisplacementsMeters;
    }
    return restoreSurfaceColumns(materials, columns);
}

} // namespace derivean::simulation::planet
