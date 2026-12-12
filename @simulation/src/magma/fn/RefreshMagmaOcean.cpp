#include "magma/fn/RefreshMagmaOcean.hpp"

#include "magma/fn/ReadSilicate.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "magma/fn/ThermalBuoyancy.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-volume/fn/Volume.hpp"

#include <cmath>
#include <limits>

namespace derivean::simulation::magma {
namespace {

void summarizeColumns(MagmaOcean& ocean) noexcept {
    ocean.elements = {};
    ocean.silicateMassKilograms = 0.0;
    ocean.enthalpyJoules = 0.0;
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
        ocean.enthalpyJoules += column.enthalpyJoules;
    }
    ocean.meanPotentialTemperatureKelvin = weightedTemperature / ocean.silicateMassKilograms;
}

} // namespace

bool refreshMagmaOcean(MagmaOcean& ocean, const world::MaterialInventory& inventory) {
    const auto& grid = *inventory.grid;
    if (ocean.layers.empty() || !grid.totalCellCount) {
        return false;
    }
    // Other parts of the world may use constituents outside the silicate law.
    std::vector<std::optional<chemistry::ElementMasses>> recipes;
    recipes.reserve(inventory.compositions.size());
    for (const auto& composition : inventory.compositions) {
        recipes.push_back(silicateFractions(composition));
    }
    ocean.cells.assign(grid.totalCellCount, {});
    for (auto& layer : ocean.layers) {
        const auto interval = meltingInterval(layer.shell.samplePressurePascals);
        if (!interval) {
            return false;
        }
        layer.cells.assign(grid.totalCellCount, {});
        double referenceDensity = 0.;
        double weightedDifference = 0.;
        double shellVolume = 0.;
        world::MaterialView view{};
        for (std::uint32_t index = 0; index < grid.totalCellCount; ++index) {
            world::readMaterialRange(inventory, world::columnAddress(grid, layer.radialIndex, index), view);
            auto& column = ocean.cells[index];
            double cellMass = 0.;
            double weightedTemperature = 0.;
            for (std::size_t position = 0; position < view.portions.size(); ++position) {
                if (world::definitionAt(view, position).identity != retainedSilicateIdentity()) {
                    return false;
                }
                const auto& portion = view.portions[position];
                const double mass = world::massKilograms(portion.balance);
                const double enthalpy = world::enthalpyJoules(portion.balance);
                const auto reading =
                    readSilicate(mass, enthalpy, layer.shell, ocean.referencePotentialTemperatureKelvin, *interval);
                if (!reading) {
                    return false;
                }
                cellMass += mass;
                weightedTemperature += mass * reading->temperatureKelvin;
                const auto& fractions = recipes.at(portion.composition);
                if (!fractions) {
                    return false;
                }
                for (std::size_t element = 0; element < fractions->size(); ++element) {
                    column.elements[element] += mass * (*fractions)[element];
                }
                column.silicateMassKilograms += mass;
                column.enthalpyJoules += enthalpy;
                column.potentialTemperatureKelvin += mass * reading->potentialTemperatureKelvin;
                column.meltFraction += mass * reading->meltFraction;
            }
            if (!(cellMass > 0.)) {
                return false;
            }
            const double volume = world::volumeCubicMeters(grid, view.owner);
            if (!(volume > 0.)) {
                return false;
            }
            const double density = cellMass / volume;
            auto& cell = layer.cells[index];
            cell.temperatureKelvin = weightedTemperature / cellMass;
            cell.bulkDensityKilogramsPerCubicMeter = density;
            if (index == 0) {
                referenceDensity = density;
            }
            weightedDifference += volume * (density - referenceDensity);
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
