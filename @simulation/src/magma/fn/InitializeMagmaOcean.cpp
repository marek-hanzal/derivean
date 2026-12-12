#include "magma/fn/InitializeMagmaOcean.hpp"

#include "interior/fn/ShellGeometry.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "magma/fn/MaterialPortions.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "magma/fn/ThermalBuoyancy.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::magma {

std::optional<MagmaOcean> initializeMagmaOcean(const sphere::VoronoiSphereGrid& grid,
                                               const chemistry::ElementMasses& elements,
                                               const interior::MantleProfile& profile) {
    // The reference adiabat is fully molten throughout this
    // pressure domain. See docs/architecture.md, Check at depth.
    if (profile.shells.empty() || !(profile.shells.back().innerPressurePascals <= 140.0e9)) {
        return {};
    }
    constexpr double meanEnthalpyJoulesPerKilogram =
        liquidusEnthalpyJoulesPerKilogram +
        liquidHeatCapacityJoulesPerKilogramKelvin * (initialMeanPotentialTemperatureKelvin - referenceLiquidusKelvin);
    const auto count = grid.totalCellCount;
    if (count == 0 || grid.cellAreasSquareMeters.size() != count ||
        !(grid.planetRadiusMeters > 0.0 && std::isfinite(grid.planetRadiusMeters)) ||
        !std::ranges::all_of(grid.cellAreasSquareMeters, [](double area) {
            return area > 0.0 && std::isfinite(area);
        })) {
        return {};
    }
    if (!std::ranges::all_of(elements, [](double mass) {
            return std::isfinite(mass) && mass >= 0.0;
        })) {
        return {};
    }
    const double meltMass = std::accumulate(elements.begin(), elements.end(), 0.0);
    MagmaOcean ocean;
    ocean.cells.resize(count);
    // The undisturbed reference adiabat has the same specific enthalpy in each sector.
    // Evaluate it once, before multiplying by mass, to avoid magnifying roundoff on maps.
    const auto phase = evaluateReferenceSilicate(1.0, meanEnthalpyJoulesPerKilogram);
    if (!phase || !(meltMass > 0.0 && std::isfinite(meltMass))) {
        return {};
    }
    ocean.layers.reserve(profile.shells.size());
    ocean.upperLayerDepthMeters = grid.planetRadiusMeters - profile.shells.front().sampleRadiusMeters;
    for (const auto& shell : profile.shells) {
        auto& layer = ocean.layers.emplace_back();
        layer.shell = shell;
        layer.cells.reserve(count);
        layer.portions.reserve(count);
        if (!(shell.referenceTemperatureKelvin > 0.0 && std::isfinite(shell.referenceTemperatureKelvin) &&
              shell.referenceDensityKilogramsPerCubicMeter > 0.0)) {
            return {};
        }
        const double perturbation = (phase->potentialTemperatureKelvin - initialMeanPotentialTemperatureKelvin) *
                                    shell.temperatureResponseToPotentialTemperature;
        const double temperature = shell.referenceTemperatureKelvin + perturbation;
        const double anomaly = thermalDensityAnomaly(shell, perturbation);
        const double buoyancy = outwardBuoyancy(shell, anomaly);
        if (!std::isfinite(buoyancy) ||
            !(temperature > 0.0 && shell.referenceDensityKilogramsPerCubicMeter + anomaly > 0.0)) {
            return {};
        }
        for (std::size_t index = 0; index < count; ++index) {
            const double volume = interior::cellVolumeCubicMeters(shell, grid, index);
            const double mass = volume * shell.referenceDensityKilogramsPerCubicMeter;
            if (!(mass > 0.0 && std::isfinite(mass))) {
                return {};
            }
            auto& portion = layer.portions.emplace_back();
            for (std::size_t element = 0; element < elements.size(); ++element) {
                portion.elements[element] = elements[element] * (mass / meltMass);
            }
            portion.enthalpyJoules = mass * meanEnthalpyJoulesPerKilogram;
            portion.potentialTemperatureKelvin = phase->potentialTemperatureKelvin;
            portion.meltFraction = phase->meltFraction;
            layer.cells.push_back({index, 1, temperature, anomaly, buoyancy});
        }
    }

    // Only the portions carry inventory. Build the public column readings
    // from those same portions, with no second allocation of the mass.
    double weightedTemperature = 0.0;
    for (std::size_t index = 0; index < count; ++index) {
        auto& column = ocean.cells[index];
        column.upperLayerBuoyancyMetersPerSecondSquared =
            ocean.layers.front().cells[index].buoyancyMetersPerSecondSquared;
        for (const auto& layer : ocean.layers) {
            for (const auto& portion : materialPortions(layer, index)) {
                for (std::size_t element = 0; element < elements.size(); ++element) {
                    column.elements[element] += portion.elements[element];
                }
                column.enthalpyJoules += portion.enthalpyJoules;
            }
        }
        column.silicateMassKilograms = std::accumulate(column.elements.begin(), column.elements.end(), 0.0);
        column.potentialTemperatureKelvin = phase->potentialTemperatureKelvin;
        column.meltFraction = phase->meltFraction;
        for (std::size_t element = 0; element < elements.size(); ++element) {
            ocean.elements[element] += column.elements[element];
        }
        ocean.silicateMassKilograms += column.silicateMassKilograms;
        ocean.enthalpyJoules += column.enthalpyJoules;
        weightedTemperature += column.silicateMassKilograms * column.potentialTemperatureKelvin;
    }
    ocean.meanPotentialTemperatureKelvin = weightedTemperature / ocean.silicateMassKilograms;
    // Refuse inconsistent geometry or inventory. Never adjust a cell to
    // repair a failed conservation check.
    constexpr double relativeTolerance = 1.0e-11;
    for (std::size_t element = 0; element < elements.size(); ++element) {
        if (!(std::abs(ocean.elements[element] - elements[element]) <= relativeTolerance * elements[element])) {
            return {};
        }
    }
    const double targetEnthalpy = meltMass * meanEnthalpyJoulesPerKilogram;
    if (!(std::abs(ocean.silicateMassKilograms / meltMass - 1.0) <= relativeTolerance) ||
        !(std::abs(ocean.enthalpyJoules / targetEnthalpy - 1.0) <= relativeTolerance) ||
        !std::isfinite(ocean.meanPotentialTemperatureKelvin)) {
        return {};
    }
    return ocean;
}

} // namespace derivean::simulation::magma
