#include "magma/fn/RefreshMagmaOcean.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-layout/fn/MaterialWindow.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-voxel/fn/IntersectCube.hpp"

#include "magma/fn/SilicateInventory.hpp"
#include "magma/fn/SilicateViscosity.hpp"
#include "magma/fn/ThermalBuoyancy.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-volume/fn/Volume.hpp"

#include <cmath>
#include <exception>
#include <limits>
#include <thread>

namespace derivean::simulation::magma {
namespace {

void summarizeColumns(MagmaOcean& ocean) noexcept {
    ocean.elements = {};
    ocean.silicateMassKilograms = 0.0;
    ocean.internalEnergyJoules = 0.;
    ocean.potentialEnthalpyJoules = 0.;
    double weightedTemperature = 0.0;
    for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
        auto& column = ocean.cells[index];
        column.upperLayerBuoyancyMetersPerSecondSquared =
            ocean.layers.front().cells[index].buoyancyMetersPerSecondSquared;
        weightedTemperature += column.potentialTemperatureKelvin;
        column.potentialTemperatureKelvin /= column.silicateMassKilograms;
        column.meltFraction /= column.silicateMassKilograms;
        for (std::size_t element = 0; element < ocean.elements.size(); ++element) {
            ocean.elements[element] += column.elements[element];
        }
        ocean.silicateMassKilograms += column.silicateMassKilograms;
        ocean.internalEnergyJoules += column.internalEnergyJoules;
        ocean.potentialEnthalpyJoules += column.potentialEnthalpyJoules;
    }
    ocean.meanPotentialTemperatureKelvin = weightedTemperature / ocean.silicateMassKilograms;
}

} // namespace

bool refreshMagmaOcean(MagmaOcean& ocean, const world::MaterialInventory& inventory) {
    const auto& grid = *inventory.grid;
    if (ocean.layers.empty() || !grid.totalCellCount) {
        return false;
    }
    // Validate the final material boundary on advance, transfer and restore.
    for (const auto& [root, layout] : inventory.layouts) {
        if (world::surfaceDisplacementMeters(inventory, root) >= 0.) {
            continue;
        }
        for (const auto& insert : layout.inserts) {
            const auto reference = world::intersectCube(grid, {}, insert.cube);
            if (!reference) {
                return false;
            }
            const auto parts = world::materialParts(inventory, insert.cube, reference->parts);
            if (!parts || std::ranges::any_of(*parts, [&](const auto& part) {
                    return world::surfaceSide(grid, part.address) < 0;
                })) {
                return false;
            }
        }
    }
    // Other parts of the world may use constituents outside the silicate law.
    std::vector<std::optional<chemistry::ElementMasses>> recipes;
    recipes.reserve(inventory.compositions.size());
    for (const auto& composition : inventory.compositions) {
        recipes.push_back(silicateFractions(composition));
    }
    ocean.cells.assign(grid.totalCellCount, {});
    for (auto& layer : ocean.layers) {
        layer.cells.resize(grid.totalCellCount);
    }
    const auto project = [&](std::uint32_t first, std::uint32_t last) {
        for (auto& layer : ocean.layers) {
            world::MaterialView view{};
            for (std::uint32_t index = first; index < last; ++index) {
                world::readMaterialRange(inventory, world::columnAddress(grid, layer.radialIndex, index), view);
                auto& column = ocean.cells[index];
                const double volume = world::volumeCubicMeters(grid, view.owner) +
                                      world::surfaceVolumeChangeCubicMeters(inventory, view.owner);
                if (!(volume > 0.)) {
                    return false;
                }
                auto& cell = layer.cells[index];
                double cellMass = 0.;
                double weightedTemperature = 0.;
                for (std::size_t position = 0; position < view.portions.size(); ++position) {
                    if (world::definitionAt(view, position).identity != retainedSilicateIdentity() ||
                        world::definitionAt(view, position).structure != "homogeneous" ||
                        view.portions[position].composition >= recipes.size() ||
                        (view.portions.size() > 1 && !inventory.layouts.contains(view.owner))) {
                        return false;
                    }
                    const auto& portion = view.portions[position];
                    const double mass = world::massKilograms(portion.balance);
                    const auto& fractions = recipes.at(portion.composition);
                    if (!fractions) {
                        return false;
                    }
                    const double support = inventory.layouts.contains(view.owner)
                                               ? world::portionSupportCubicMeters(inventory, {view.owner, position})
                                               : volume;
                    const auto reading = localState(portion.balance, support, formationOffset(*fractions), layer.shell);
                    if (!reading) {
                        return false;
                    }
                    const auto temperature =
                        potentialTemperature(*reading, layer.shell, ocean.referencePotentialTemperatureKelvin);
                    const auto localInterval = meltingInterval(reading->pressurePascals);
                    if (!localInterval) {
                        return false;
                    }
                    if (position == 0) {
                        const SilicateReading phase{temperature, reading->temperatureKelvin, reading->meltFraction};
                        cell.pressurePascals = reading->pressurePascals;
                        cell.soundSpeedMetersPerSecond = reading->soundSpeedMetersPerSecond;
                        cell.viscosityPascalSeconds =
                            silicateViscosity(reading->pressurePascals, phase, *localInterval).effectivePascalSeconds;
                        cell.speedMetersPerSecond =
                            world::computeVectorLength(world::momentumKilogramMetersPerSecond(portion.balance)) / mass;
                    }
                    cellMass += mass;
                    weightedTemperature += mass * reading->temperatureKelvin;
                    for (std::size_t element = 0; element < fractions->size(); ++element) {
                        column.elements[element] += mass * (*fractions)[element];
                    }
                    column.silicateMassKilograms += mass;
                    column.internalEnergyJoules += world::internalEnergyJoules(portion.balance);
                    column.potentialEnthalpyJoules += mass * referenceEnthalpyJoulesPerKilogram(temperature);
                    column.potentialTemperatureKelvin += mass * temperature;
                    column.meltFraction += mass * reading->meltFraction;
                }
                if (!(cellMass > 0.)) {
                    return false;
                }
                const double density = cellMass / volume;
                cell.temperatureKelvin = weightedTemperature / cellMass;
                cell.bulkDensityKilogramsPerCubicMeter = density;
            }
        }
        return true;
    };
    // Columns are independent. Retain the same summation order for every
    // column and depth, including when a checkpoint pages blocks in on demand.
    const auto workers =
        std::min(std::max(2u, std::thread::hardware_concurrency()) - 1u, std::max(1u, grid.totalCellCount / 512u));
    std::vector<std::exception_ptr> errors(workers);
    std::vector<int> valid(workers);
    const auto run = [&](unsigned worker) {
        try {
            valid[worker] =
                project(grid.totalCellCount * worker / workers, grid.totalCellCount * (worker + 1) / workers);
        } catch (...) {
            errors[worker] = std::current_exception();
        }
    };
    {
        std::vector<std::jthread> tasks;
        for (unsigned worker = 1; worker < workers; ++worker) {
            tasks.emplace_back(run, worker);
        }
        run(0);
    }
    for (unsigned worker = 0; worker < workers; ++worker) {
        if (errors[worker]) {
            std::rethrow_exception(errors[worker]);
        }
        if (!valid[worker]) {
            return false;
        }
    }
    for (auto& layer : ocean.layers) {
        const double referenceDensity = layer.cells.front().bulkDensityKilogramsPerCubicMeter;
        double weightedDifference = 0.;
        double shellVolume = 0.;
        for (std::uint32_t index = 0; index < grid.totalCellCount; ++index) {
            const auto address = world::columnAddress(grid, layer.radialIndex, index);
            const double volume =
                world::volumeCubicMeters(grid, address) + world::surfaceVolumeChangeCubicMeters(inventory, address);
            weightedDifference += volume * (layer.cells[index].bulkDensityKilogramsPerCubicMeter - referenceDensity);
            shellVolume += volume;
        }
        const double mean = referenceDensity + weightedDifference / shellVolume;
        for (auto& cell : layer.cells) {
            const double density = cell.bulkDensityKilogramsPerCubicMeter;
            cell.densityAnomalyKilogramsPerCubicMeter = density - mean;
            cell.buoyancyMetersPerSecondSquared = outwardBuoyancy(layer.shell, density, mean);
            if (!std::isfinite(cell.buoyancyMetersPerSecondSquared)) {
                return false;
            }
        }
    }
    summarizeColumns(ocean);
    return std::isfinite(ocean.meanPotentialTemperatureKelvin);
}

} // namespace derivean::simulation::magma
