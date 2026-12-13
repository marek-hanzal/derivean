#pragma once

#include "hydrostatics/fn/Hydrostatics.hpp"
#include "isostasy/fn/ReferenceIsostasy.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "planet/schema/PlanetState.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <numeric>

namespace derivean::simulation::planet {

// Reconstruct from the exact anchor stocks, including at a closed checkpoint.
// The underlying layer and the top move the two shared radial cuts.
[[nodiscard]] inline bool restoreSurfaceColumns(const PlanetMaterials& materials, SilicateColumnState& columns) {
    if (!materials.network || !materials.inventory || !materials.inventory->grid) {
        return false;
    }
    const auto& grid = *materials.inventory->grid;
    const auto& network = *materials.network;
    const auto width = grid.totalCellCount;
    if (grid.sphericalRadiiMeters.size() < 4 || columns.massCounts.size() < 2 * width ||
        columns.massKilograms.size() != columns.massCounts.size() ||
        network.referenceSurfaceMassCounts.size() != width || network.referenceBasalMassCounts.size() != width) {
        return false;
    }
    const auto top = columns.massCounts.size() - width;
    const auto basal = top - width;
    columns.heightMeters.resize(width);
    columns.basalDisplacementsMeters.resize(width);
    const auto reference = referenceIsostasy(grid, network);
    for (std::size_t cell = 0; cell < width; ++cell) {
        const auto upper = columns.massCounts[top + cell];
        const auto lower = columns.massCounts[basal + cell];
        if (upper <= 0 || lower <= 0) {
            return false;
        }
        const auto shape =
            isostaticColumn(reference, grid.cellAreasSquareMeters[cell],
                            world::massKilograms({.mass = lower - network.referenceBasalMassCounts[cell]}),
                            world::massKilograms({.mass = upper - network.referenceSurfaceMassCounts[cell]}));
        if (!shape || !resolvedRelief(reference, *shape)) {
            return false;
        }
        columns.massKilograms[top + cell] = world::massKilograms({.mass = upper});
        columns.massKilograms[basal + cell] = world::massKilograms({.mass = lower});
        columns.heightMeters[cell] = shape->heightMeters;
        columns.basalDisplacementsMeters[cell] = shape->basalDisplacementMeters;
    }
    return true;
}

[[nodiscard]] inline bool readSilicateColumns(const PlanetState& confirmed, SilicateColumnState& columns) {
    const auto& grid = *confirmed.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto& inventory = *confirmed.materials->inventory;
    const auto& history = confirmed.thermal;
    const auto layers = radii.size() - 2;
    const std::size_t count = layers * grid.totalCellCount;
    const bool partial = !time::areSimulationClocksEqual(history.anchor, confirmed.clock);
    if (!validThermalInterval(history.anchor, confirmed.clock) ||
        history.appliedEnergyCounts.size() != (partial ? count : 0) ||
        history.appliedSurfaceMassCounts.size() != (partial ? 2 * grid.totalCellCount : 0) ||
        !inventory.partition.empty() || !inventory.layouts.empty() || !inventory.partIndex.empty()) {
        return false;
    }
    columns.massCounts.reserve(count);
    columns.massKilograms.reserve(count);
    columns.energyCounts.reserve(count);
    columns.temperatureKelvin.resize(count);
    columns.meltMassFraction.resize(count);
    const auto planeSize = grid.panelWidth * grid.panelWidth;
    for (std::size_t layer = 0; layer < layers; ++layer) {
        const double center = std::midpoint(radii[layer], radii[layer + 1]);
        const auto sample = sampleHydrostaticProfile(*confirmed.materials->hydrostaticProfile, center);
        if (!sample || !(sample->referenceDensityKilogramsPerCubicMeter > 0.)) {
            return false;
        }
        const auto interval = silicateMeltingInterval(sample->pressurePascals);
        if (!interval) {
            return false;
        }
        columns.meltingIntervals.push_back(*interval);
        if (layer == 0) {
            // One dry, incompressible end member throughout. Lebrun et al.
            // (2013), Table 1 and section 2, k = diffusivity * density * capacity.
            constexpr double diffusivitySquareMetersPerSecond = 1.e-6;
            columns.conductivityWattsPerMeterKelvin = diffusivitySquareMetersPerSecond *
                                                      sample->referenceDensityKilogramsPerCubicMeter *
                                                      silicateHeatCapacityJoulesPerKilogramKelvin;
        }
        const auto plane = static_cast<std::uint32_t>(layer) + grid.transitionIntervals;
        // The unrefined shell uses panel-major planes in the same order as
        // surface cells. Keep even a cold plane pinned until the last range.
        for (std::uint32_t cell = 0; cell < grid.totalCellCount; cell += planeSize) {
            const auto address = world::columnAddress(grid, plane, cell);
            const auto block = world::readBlock(inventory, address.block, plane);
            if (!block || block->ranges.size() != planeSize) {
                return false;
            }
            for (const auto& range : block->ranges) {
                if (range.state != world::MaterialState::Single || range.count != 1 ||
                    world::definitionAt(inventory, *block, range.first).identity.name != "silicate") {
                    return false;
                }
                const auto& balance = block->portions.at(range.first).balance;
                auto energy = balance.internalEnergy;
                if (partial &&
                    __builtin_sub_overflow(energy, history.appliedEnergyCounts[columns.energyCounts.size()], &energy)) {
                    return false;
                }
                auto mass = balance.mass;
                if (partial && layer + 2 >= layers &&
                    __builtin_sub_overflow(
                        mass,
                        history.appliedSurfaceMassCounts[columns.massCounts.size() - (count - 2 * grid.totalCellCount)],
                        &mass)) {
                    return false;
                }
                if (energy <= 0 || balance.mass <= 0 || mass <= 0 ||
                    balance.momentum != std::array<world::QuantityCount, 3>{}) {
                    return false;
                }
                columns.massCounts.push_back(mass);
                columns.massKilograms.push_back(world::massKilograms({.mass = mass}));
                columns.energyCounts.push_back(energy);
            }
        }
    }
    return restoreSurfaceColumns(*confirmed.materials, columns);
}

[[nodiscard]] inline std::shared_ptr<const PlanetMaterials> publishSilicateColumns(
    const PlanetMaterials& previous, const SilicateColumnState& columns, std::shared_ptr<const MantleFlow> flow,
    std::shared_ptr<const FaultSurvey> survey) {
    auto inventory = *previous.inventory;
    inventory.surfaceDisplacementsMeters = columns.heightMeters;
    inventory.basalDisplacementsMeters = columns.basalDisplacementsMeters;
    const auto& grid = *inventory.grid;
    const auto planeSize = grid.panelWidth * grid.panelWidth;
    for (std::uint32_t layer = 0; layer < columns.meltingIntervals.size(); ++layer) {
        for (std::uint32_t cell = 0; cell < grid.totalCellCount; cell += planeSize) {
            const auto address = world::columnAddress(grid, grid.transitionIntervals + layer, cell);
            auto& block = world::writableBlock(inventory, address);
            for (std::size_t offset = 0; offset < planeSize; ++offset) {
                auto& balance = block.portions.at(block.ranges.at(offset).first).balance;
                const auto index = layer * grid.totalCellCount + cell + offset;
                balance.mass = columns.massCounts[index];
                balance.internalEnergy = columns.energyCounts[index];
            }
        }
    }
    return std::make_shared<const PlanetMaterials>(
        std::make_shared<const world::MaterialInventory>(std::move(inventory)), previous.hydrostaticProfile,
        previous.contacts, std::move(flow), previous.network, std::move(survey));
}

} // namespace derivean::simulation::planet
