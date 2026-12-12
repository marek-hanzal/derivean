#include "magma/fn/InitializeMagmaOcean.hpp"

#include "interior/fn/ShellGeometry.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "magma/fn/MaterialPortions.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "magma/fn/ThermalBuoyancy.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace derivean::simulation::magma {
namespace {

// Uniform orientation in solid angle. The seed only rotates the initial field.
math::Vector3Double dipoleDirection(std::uint64_t seed) noexcept {
    const double vertical = math::sampleDeterministicSignedUnit(seed, 0);
    const double longitude = std::numbers::pi * math::sampleDeterministicSignedUnit(seed, 1);
    const double horizontal = std::sqrt(1.0 - vertical * vertical);
    return {horizontal * std::cos(longitude), vertical, horizontal * std::sin(longitude)};
}

} // namespace

std::optional<MagmaOcean> initializeMagmaOcean(const sphere::VoronoiSphereGrid& grid, std::uint64_t seed,
                                               const chemistry::ElementMasses& elements,
                                               const interior::MantleProfile& profile) {
    // The initial temperature interval is fully molten throughout this
    // pressure domain. See docs/architecture.md, Check at depth.
    if (profile.shells.empty() || !(profile.shells.back().innerPressurePascals <= 140.0e9)) {
        return {};
    }
    constexpr double meanEnthalpyJoulesPerKilogram =
        liquidusEnthalpyJoulesPerKilogram +
        liquidHeatCapacityJoulesPerKilogramKelvin * (initialMeanPotentialTemperatureKelvin - referenceLiquidusKelvin);
    constexpr double amplitudeJoulesPerKilogram =
        initialDipoleAmplitudeKelvin * liquidHeatCapacityJoulesPerKilogramKelvin;
    const auto count = grid.totalCellCount;
    const double area = grid.totalSurfaceAreaSquareMeters;
    const double radiusSquared = grid.planetRadiusMeters * grid.planetRadiusMeters;
    if (count == 0 || grid.cellAreasSquareMeters.size() != count || grid.cellNormalIntegrals.size() != count ||
        !(area > 0.0) || !std::isfinite(area) || !(grid.planetRadiusMeters > 0.0) || !std::isfinite(radiusSquared)) {
        return {};
    }
    const auto axis = dipoleDirection(seed);
    if (!std::ranges::all_of(elements, [](double mass) {
            return std::isfinite(mass) && mass >= 0.0;
        })) {
        return {};
    }
    const double meltMass = std::accumulate(elements.begin(), elements.end(), 0.0);
    MagmaOcean ocean;
    ocean.cells.resize(count);
    std::vector<double> specificEnthalpies(count);

    for (std::size_t index = 0; index < count; ++index) {
        const double cellArea = grid.cellAreasSquareMeters[index];
        if (!std::isfinite(cellArea) || !(cellArea > 0.0)) {
            return {};
        }
        // Integrate the same continuous dipole over the true polygon on
        // either grid. The normal integral of the closed sphere is zero.
        const double projection =
            math::computeDotProduct(grid.cellNormalIntegrals[index], axis) * radiusSquared / cellArea;
        if (!(std::abs(projection) <= 1.0)) {
            return {};
        }
        specificEnthalpies[index] = meanEnthalpyJoulesPerKilogram + amplitudeJoulesPerKilogram * projection;
    }

    ocean.layers.reserve(profile.shells.size());
    ocean.upperLayerDepthMeters = grid.planetRadiusMeters - profile.shells.front().sampleRadiusMeters;
    for (const auto& shell : profile.shells) {
        auto& layer = ocean.layers.emplace_back();
        layer.shell = shell;
        layer.cells.reserve(count);
        layer.portions.reserve(count);
        double integratedAnomaly = 0.0;
        for (std::size_t index = 0; index < count; ++index) {
            const double volume = interior::cellVolumeCubicMeters(shell, grid, index);
            const double mass = volume * shell.referenceDensityKilogramsPerCubicMeter;
            const double enthalpy = mass * specificEnthalpies[index];
            const auto phase = evaluateReferenceSilicate(mass, enthalpy);
            if (!phase || phase->meltFraction != 1.0) {
                return {};
            }
            auto& portion = layer.portions.emplace_back();
            for (std::size_t element = 0; element < elements.size(); ++element) {
                portion.elements[element] = elements[element] * (mass / meltMass);
            }
            portion.enthalpyJoules = enthalpy;
            portion.potentialTemperatureKelvin = phase->potentialTemperatureKelvin;
            portion.meltFraction = phase->meltFraction;
            const double perturbation = (phase->potentialTemperatureKelvin - initialMeanPotentialTemperatureKelvin) *
                                        shell.temperatureResponseToPotentialTemperature;
            const double temperature = shell.referenceTemperatureKelvin + perturbation;
            const double anomaly = thermalDensityAnomaly(shell, perturbation);
            const double buoyancy = outwardBuoyancy(shell, anomaly);
            if (!std::isfinite(buoyancy) || !(temperature > 0.0) ||
                !(shell.referenceDensityKilogramsPerCubicMeter + anomaly > 0.0)) {
                return {};
            }
            integratedAnomaly += anomaly * volume;
            layer.cells.push_back({index, 1, temperature, anomaly, buoyancy});
        }
        // The imposed dipole has no spherical mean. Reject a biased shell
        // without changing any individual cell.
        if (!(std::abs(integratedAnomaly) <=
              1.0e-11 * shell.volumeCubicMeters * shell.referenceDensityKilogramsPerCubicMeter)) {
            return {};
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
        const auto phase = evaluateReferenceSilicate(column.silicateMassKilograms, column.enthalpyJoules);
        if (!phase) {
            return {};
        }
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
