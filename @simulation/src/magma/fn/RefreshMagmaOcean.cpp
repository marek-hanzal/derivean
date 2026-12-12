#include "magma/fn/RefreshMagmaOcean.hpp"

#include "interior/fn/ShellGeometry.hpp"
#include "magma/fn/CompressedSilicate.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "magma/fn/ThermalBuoyancy.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::magma {
namespace {

// Only lateral contrasts contribute to buoyancy. The spherically symmetric
// part of the radial force belongs to the pressure reference.
bool resolveBuoyancy(MantleLayer& layer, double meanTemperature) noexcept {
    const auto& shell = layer.shell;
    for (auto& cell : layer.cells) {
        // Do not turn phase inversion roundoff in an isothermal shell into a current.
        const double difference = cell.temperatureKelvin - meanTemperature;
        const double resolution = 8.0 * std::numeric_limits<double>::epsilon() * meanTemperature;
        const double anomaly = thermalDensityAnomaly(shell, std::abs(difference) <= resolution ? 0.0 : difference);
        cell.densityAnomalyKilogramsPerCubicMeter = anomaly;
        cell.buoyancyMetersPerSecondSquared = outwardBuoyancy(shell, anomaly);
        if (!std::isfinite(cell.buoyancyMetersPerSecondSquared) ||
            !(shell.referenceDensityKilogramsPerCubicMeter + anomaly > 0.0)) {
            return false;
        }
    }
    return true;
}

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

bool refreshMagmaOcean(MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid) {
    if (ocean.layers.empty() || !grid.totalCellCount || grid.cellAreasSquareMeters.size() != grid.totalCellCount) {
        return false;
    }
    ocean.cells.assign(grid.totalCellCount, {});
    for (auto& layer : ocean.layers) {
        const auto& shell = layer.shell;
        const auto interval = meltingInterval(shell.samplePressurePascals);
        if (!interval || layer.cells.size() != grid.totalCellCount || layer.portions.size() != grid.totalCellCount) {
            return false;
        }
        double referenceTemperature = 0;
        double weightedDifference = 0.0;
        for (std::size_t index = 0; index < grid.totalCellCount; ++index) {
            auto& cell = layer.cells[index];
            if (cell.firstPortion != index || cell.portionCount != 1) {
                return false;
            }
            auto& portion = layer.portions[index];
            auto& column = ocean.cells[index];
            const double mass =
                interior::cellVolumeCubicMeters(shell, grid, index) * shell.referenceDensityKilogramsPerCubicMeter;
            const auto reference = evaluateReferenceSilicate(mass, portion.enthalpyJoules);
            if (!reference) {
                return false;
            }
            const auto local = compressedSilicate(*reference, ocean.referencePotentialTemperatureKelvin,
                                                  shell.referenceTemperatureKelvin,
                                                  shell.temperatureResponseToPotentialTemperature, *interval);
            if (!(local.temperatureKelvin > 0.0 && std::isfinite(local.temperatureKelvin))) {
                return false;
            }
            portion.potentialTemperatureKelvin = reference->potentialTemperatureKelvin;
            portion.meltFraction = local.meltFraction;
            cell.temperatureKelvin = local.temperatureKelvin;
            if (index == 0) {
                referenceTemperature = local.temperatureKelvin;
            }
            weightedDifference += mass * (local.temperatureKelvin - referenceTemperature);
            for (std::size_t element = 0; element < portion.elements.size(); ++element) {
                column.elements[element] += portion.elements[element];
            }
            column.silicateMassKilograms += mass;
            column.enthalpyJoules += portion.enthalpyJoules;
            column.potentialTemperatureKelvin += mass * portion.potentialTemperatureKelvin;
            column.meltFraction += mass * portion.meltFraction;
            column.peakConvectiveFluxWattsPerSquareMeter =
                std::max(column.peakConvectiveFluxWattsPerSquareMeter, cell.innerFaceConvectiveFluxWattsPerSquareMeter);
        }
        const double shellMass = shell.volumeCubicMeters * shell.referenceDensityKilogramsPerCubicMeter;
        if (!resolveBuoyancy(layer, referenceTemperature + weightedDifference / shellMass)) {
            return false;
        }
    }
    summarizeColumns(ocean);
    return std::isfinite(ocean.meanPotentialTemperatureKelvin);
}

} // namespace derivean::simulation::magma
