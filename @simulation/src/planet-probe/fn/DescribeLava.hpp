#pragma once

#include "fault-history/schema/FaultState.hpp"
#include "planet-probe/fn/DescribeLavaAccounts.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava/fn/LavaRelief.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <cmath>
#include <optional>
#include <utility>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeLavaPosition(const world::MaterialInventory& inventory,
                                                         world::Vector3Double direction) {
    const auto& grid = *inventory.grid;
    const auto cell = world::locateSurfaceCell(grid, direction);
    auto location = describeSurfaceLocation(cell, direction);
    if (cell >= grid.totalCellCount || location.is_null()) {
        return nullptr;
    }
    if (inventory.terrain) {
        const auto column = world::terrainColumn(*inventory.terrain, direction);
        if (!std::isfinite(column.surfaceHeightMeters) || !std::isfinite(column.floorHeightMeters) ||
            !std::isfinite(column.ceilingHeightMeters)) {
            return nullptr;
        }
        location["surfaceHeightMeters"] = column.surfaceHeightMeters;
        if (world::hasTerrainGap(column)) {
            location["floorHeightMeters"] = column.floorHeightMeters;
            location["ceilingHeightMeters"] = column.ceilingHeightMeters;
        }
    }
    return location;
}

[[nodiscard]] inline bool appendLavaChannel(nlohmann::json& entry, const world::Terrain& terrain, std::uint32_t cell,
                                            std::uint32_t markerIndex) {
    // The local index can also contain neighbouring and unrelated contacts.
    for (const auto index : world::terrainRiftIndices(terrain, cell)) {
        const auto& rift = terrain.rifts[index];
        if (rift.markerIndex != markerIndex) {
            continue;
        }
        const auto& channel = rift.lava;
        if (!std::isfinite(channel.fillMeters) || !std::isfinite(channel.gapMeters) ||
            !std::isfinite(channel.roofMeters)) {
            return false;
        }
        // Equivalent thicknesses on the untapered reach, distinct from the radial cuts above.
        entry["channel"] = {{"fillMeters", channel.fillMeters},        {"gapMeters", channel.gapMeters},
                            {"roofMeters", channel.roofMeters},        {"halfLengthMeters", rift.halfLengthMeters},
                            {"tipLengthMeters", rift.tipLengthMeters}, {"halfMouthMeters", rift.halfMouthMeters},
                            {"halfBaseMeters", rift.halfBaseMeters},   {"overlapMeters", rift.overlapMeters},
                            {"halfStepMeters", rift.halfStepMeters}};
        break;
    }
    return true;
}

[[nodiscard]] inline bool appendLavaSite(nlohmann::json& entry, const world::MaterialInventory& inventory,
                                         const world::LavaDeposit& deposit, std::uint32_t cell,
                                         const FaultMarker& marker) {
    const auto location = describeLavaPosition(inventory, marker.direction);
    if (location.is_null() ||
        !(std::abs(world::computeVectorLengthSquared(marker.normal) - 1.) <= world::projectionRoundoff) ||
        !(std::abs(world::computeDotProduct(marker.normal, marker.direction)) <= world::projectionRoundoff)) {
        return false;
    }
    entry.update(location);
    const auto strike = world::computeCrossProduct(marker.direction, marker.normal);
    entry["normalUnit"] = describeCoordinates(marker.normal);
    entry["strikeUnit"] = describeCoordinates(strike);
    if (inventory.terrain && !appendLavaChannel(entry, *inventory.terrain, cell, deposit.markerIndex)) {
        return false;
    }

    const double radius = inventory.grid->planetRadiusMeters;
    const world::MaterialFrame frame{world::scaleVector(marker.direction, radius),
                                     {marker.normal, strike, marker.direction}};
    auto stations = describeLavaStations(deposit.stationMass, [&](std::size_t index) {
        // Only query the station geometry. No volume is added to the published terrain.
        const auto lobe = world::lavaLobe(frame, index, 0.);
        auto station = describeLavaPosition(inventory, world::lavaStationDirection(frame, radius, index));
        if (station.is_null() || !std::isfinite(lobe.radiusMeters)) {
            return nlohmann::json(nullptr);
        }
        station["lobeRadiusMeters"] = lobe.radiusMeters;
        station["innerRadiusMeters"] = lobe.innerRadiusMeters;
        if (index) {
            station["ring"] = (index - 1) / world::lavaSectors;
            station["sector"] = (index - 1) % world::lavaSectors;
        }
        return station;
    });
    if (stations.is_null()) {
        return false;
    }
    entry["stations"] = std::move(stations);
    return true;
}

[[nodiscard]] inline bool appendLavaDeposits(nlohmann::json& reading, const PlanetMaterials& materials,
                                             std::uint32_t column, bool opening) {
    const auto& inventory = *materials.inventory;
    const auto& flow = materials.mantleFlow;
    const auto& deposits = opening ? flow->openingMagma.lava : inventory.magma.lava;
    const auto& grid = *inventory.grid;
    LavaTotals planet{};
    LavaTotals local{};
    auto entries = nlohmann::json::array();
    std::optional<std::uint32_t> previous;
    for (const auto& deposit : deposits) {
        const auto totals = lavaTotals(deposit, deposit.pulses);
        const auto index = deposit.markerIndex;
        if (index >= grid.totalCellCount || (previous && index <= *previous) ||
            !std::isfinite(deposit.gapVolumeCubicMeters) || deposit.gapVolumeCubicMeters < 0. || !totals ||
            !addLavaTotals(planet, *totals)) {
            return false;
        }
        previous = index;
        if (!flow) {
            continue;
        }
        // Follow the same markers at both endpoints even when motion crosses a panel edge.
        const auto& marker = flow->faults->markers[index];
        // A melted frame no longer has a current host. Its receipt still belongs
        // to the last known location, before the tagged material was assimilated.
        auto direction = marker.direction;
        if (opening && direction == world::Vector3Double{}) {
            if (!flow->openingFaults || flow->openingFaults->markers.size() != grid.totalCellCount) {
                return false;
            }
            direction = flow->openingFaults->markers[index].direction;
        }
        const auto cell = world::locateSurfaceCell(grid, direction);
        if (cell >= grid.totalCellCount) {
            return false;
        }
        if (cell != column) {
            continue;
        }
        if (!addLavaTotals(local, *totals)) {
            return false;
        }
        auto entry = describeLavaTotals(*totals);
        entry["markerIndex"] = index;
        entry["gapVolumeCubicMeters"] = deposit.gapVolumeCubicMeters;
        if (opening) {
            entry["stations"] = describeLavaStations(deposit.stationMass);
        } else if (!appendLavaSite(entry, inventory, deposit, cell, marker)) {
            return false;
        }
        entries.push_back(std::move(entry));
    }
    reading["planet"] = describeLavaTotals(planet);
    if (flow) {
        reading["byCell"] = describeLavaTotals(local);
        reading["deposits"] = std::move(entries);
    }
    return true;
}

[[nodiscard]] inline bool appendLava(nlohmann::json& volume, const PlanetMaterials& materials, std::uint32_t column) {
    if (!materials.inventory || !materials.inventory->grid || column >= materials.inventory->grid->totalCellCount) {
        return false;
    }
    const auto& flow = materials.mantleFlow;
    const auto& deposits = materials.inventory->magma.lava;
    if (!flow && deposits.empty()) {
        return true;
    }
    const auto& grid = *materials.inventory->grid;
    nlohmann::json reading{{"massFractionBits", world::massFractionBits},
                           {"energyFractionBits", world::internalEnergyFractionBits},
                           {"includedInHostStock", true}};
    if (flow) {
        // An observed quiet interval has empty accounts even before the first fault marker.
        const bool hasMaterial = !deposits.empty() || !flow->openingMagma.lava.empty() || !flow->lavaPulses.empty();
        if ((hasMaterial && (!flow->faults || flow->faults->markers.size() != grid.totalCellCount)) ||
            !appendTransportInterval(reading, *flow) ||
            !appendLavaDeposits(reading["opening"], materials, column, true)) {
            return false;
        }
        reading["cellIndex"] = column;
        reading["sectorCount"] = world::lavaSectors;
        reading["firstRadiusMeters"] = world::firstLavaRadiusMeters;
        auto pulses = nlohmann::json::array();
        for (const auto& pulse : flow->lavaPulses) {
            if (pulse.markerIndex >= grid.totalCellCount || pulse.cellIndex >= grid.totalCellCount ||
                world::locateSurfaceCell(grid, flow->faults->markers[pulse.markerIndex].direction) != pulse.cellIndex) {
                return false;
            }
            if (pulse.cellIndex == column) {
                auto entry = describeLavaPulse(pulse);
                if (entry.is_null()) {
                    return false;
                }
                pulses.push_back(std::move(entry));
            }
        }
        reading["pulses"] = std::move(pulses);
    }
    if (!appendLavaDeposits(reading, materials, column, false)) {
        return false;
    }
    volume["lava"] = std::move(reading);
    return true;
}

} // namespace derivean::simulation::planet
