#pragma once

#include "material-slice/fn/ReadMaterialSlice.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Partition.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <set>

namespace derivean::engine::test {

inline bool verifyMaterialSlice() {
    using namespace world;
    constexpr double radiusMeters = 10000.;
    constexpr std::array radii{6000., radiusMeters, 12000.};
    const auto grid = buildWorldGrid(12, radii, radiusMeters);
    const MaterialIdentity rock{"silicate", 1};
    const MaterialIdentity metal{"metal", 1};
    const MaterialIdentity differentVersion{"metal", 2};
    auto inventory = makeInventory(grid, {{rock, "solid"}, {metal, "solid"}, {differentVersion, "solid"}},
                                   {{{{"sample", 1.}}}}, {"origin"})
                         .value();
    const auto fill = [&](VolumeAddress address, const MaterialIdentity& identity, double density,
                          double specificEnergy) {
        const double mass = density * volumeCubicMeters(*grid, address);
        const MaterialPortion portion{.balance = makeBalance(mass, specificEnergy * mass).value(), .origin = address};
        return assignMaterial(inventory, address, std::array{MaterialContribution{identity, portion}});
    };

    const auto shell = columnAddress(*grid, grid->transitionIntervals, 0);
    if (!fill(shell, rock, 3000., 4000000.) ||
        !fill(columnAddress(*grid, grid->transitionIntervals, 1), differentVersion, 9000., 4520000.) ||
        !assignMaterial(inventory, columnAddress(*grid, grid->transitionIntervals + 1, 0), {}) ||
        !splitVolume(*grid, inventory.partition, shell, Division::Depth)) {
        return false;
    }
    const auto surface = readMaterialSlice(inventory, 0.);
    const auto outside = readMaterialSlice(inventory, -0.000001);
    const auto inside = readMaterialSlice(inventory, 0.000001);
    if (surface.size() != grid->totalCellCount || outside.size() != surface.size() || inside.size() != surface.size() ||
        surface[0].material.state != MaterialState::Empty || surface[0].material.densityKilogramsPerCubicMeter != 0. ||
        surface[0].material.specificInternalEnergyJoulesPerKilogram ||
        surface[0].material.specificEnergyDeviationJoulesPerKilogram ||
        outside[0].material.state != MaterialState::Empty || surface[1].material.state != MaterialState::Unavailable ||
        surface[1].material.densityKilogramsPerCubicMeter ||
        surface[1].material.specificEnergyDeviationJoulesPerKilogram ||
        inside[1].material.identity != differentVersion ||
        !inside[1].material.specificInternalEnergyJoulesPerKilogram ||
        inside[1].material.specificEnergyDeviationJoulesPerKilogram ||
        surface[1].material.specificInternalEnergyJoulesPerKilogram || inside[0].material.identity != rock ||
        inside[0].volumeCubicMeters >= volumeCubicMeters(*grid, shell) ||
        !readMaterialSlice(inventory, radiusMeters + 1.).empty()) {
        return false;
    }
    // A cut changes the displayed geometry, while the parent still owns all of the stock.
    const auto matches = [](const MaterialReading& reading, double density, double energy, double deviation) {
        // Multiplication by the owner volume, balance conversion and division each round once.
        constexpr double tolerance = 8. * std::numeric_limits<double>::epsilon();
        const auto actualDensity = reading.densityKilogramsPerCubicMeter.value_or(-1.);
        const auto actualEnergy = reading.specificInternalEnergyJoulesPerKilogram.value_or(-1.);
        const auto actualDeviation =
            reading.specificEnergyDeviationJoulesPerKilogram.value_or(std::numeric_limits<double>::quiet_NaN());
        if (std::abs(actualDensity - density) <= tolerance * density &&
            std::abs(actualEnergy - energy) <= tolerance * energy &&
            std::abs(actualDeviation - deviation) <= tolerance * energy) {
            return true;
        }
        std::fprintf(stderr,
                     "Expected %.17g kg/m³, %.17g J/kg, deviation %.17g J/kg, got %.17g kg/m³, %.17g J/kg, "
                     "deviation %.17g J/kg (density tolerance %.3g kg/m³, energy tolerance %.3g J/kg)\n",
                     density, energy, deviation, actualDensity, actualEnergy, actualDeviation, tolerance * density,
                     tolerance * energy);
        return false;
    };
    if (!matches(inside[0].material, 3000., 4000000., 0.)) {
        return false;
    }

    // One radius traverses both cube and transition planes. Surface order revisits many planes.
    constexpr double crossingDepth = 7500.;
    std::set<VolumeAddress> owners;
    std::set<std::pair<std::uint32_t, std::uint32_t>> planes;
    for (const auto& direction : grid->cellDirections) {
        const auto owner = sampleVolume(*grid, {}, direction, crossingDepth).value().address;
        planes.emplace(owner.block, owner.root[2]);
        if (owners.insert(owner).second && !fill(owner, metal, 9000., 4500000.)) {
            return false;
        }
    }
    const VolumeAddress center{centerBlock, {6, 6, 6}};
    if (!fill(center, metal, 9500., 4600000.) || owners.begin()->block == centerBlock ||
        owners.rbegin()->block != centerBlock) {
        return false;
    }
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@app") {
        directory = directory.parent_path();
    }
    directory /= ".out";
    std::filesystem::create_directories(directory);
    const auto path =
        directory / ("slice-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    auto stored = saveInventory(path, inventory, {}, 1);
    const auto crossing = readMaterialSlice(*stored, crossingDepth);
    const auto reads = blockResidency(*stored).reads;
    evictStoredBlocks(*stored);
    const auto origin = readMaterialSlice(*stored, radiusMeters);
    const auto centerReads = blockResidency(*stored).reads - reads;
    stored.reset();
    std::filesystem::remove(path);
    std::printf("Material slice: %u rays, %zu owners, %zu planes, %zu reads, center %zu read\n", grid->totalCellCount,
                owners.size(), planes.size(), reads, centerReads);
    return crossing.size() == grid->totalCellCount && origin.size() == crossing.size() && reads == planes.size() &&
           centerReads == 1 &&
           std::ranges::all_of(crossing,
                               [&](const auto& point) {
                                   return point.material.identity == metal &&
                                          matches(point.material, 9000., 4500000., 0.);
                               }) &&
           std::ranges::all_of(origin, [&](const auto& point) {
               return point.material.identity == metal && matches(point.material, 9500., 4600000., 100000.);
           });
}

} // namespace derivean::engine::test
