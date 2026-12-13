#include "silicate-energy/fn/Compression.hpp"

#include "interior/fn/MantleThermodynamics.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "pyrolite/fn/LiquidState.hpp"
#include "pyrolite/fn/SolidDensity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::simulation::magma {
namespace {

// Manolopoulos B2, B12 and C6 give (du/dρ) at fixed T = (p − T (dp/dT) at fixed ρ) / ρ².
// The Caracas interpolation is linear in temperature. Integrate each BM3
// isotherm analytically, then take the temperature-independent intercept.
double strainEnergy(const interior::MeltIsotherm& isotherm, double density) noexcept {
    const double ratio = std::cbrt(density / isotherm.densityKilogramsPerCubicMeter);
    const double strain = ratio * ratio - 1.;
    return 9. / 8. * isotherm.bulkModulusPascals / isotherm.densityKilogramsPerCubicMeter * strain * strain *
           (1. + .5 * (isotherm.pressureSlope - 4.) * strain);
}

double meltPrimitive(double density) noexcept {
    return (interior::hotterMelt.temperatureKelvin * strainEnergy(interior::coolerMelt, density) -
            interior::coolerMelt.temperatureKelvin * strainEnergy(interior::hotterMelt, density)) /
           interior::meltIntervalKelvin;
}

// Approximate the solid intercept along the 300 K table isotherm. In each
// 0.1 GPa strip use the 300–350 K derivative at its midpoint and interpolate
// pressure linearly in specific volume. Integrate once per process.
constexpr double pressureSpacingPascals = 1.e8;
constexpr std::size_t pressureIntervals = 1400;
constexpr double referenceTemperatureKelvin = 300.;
constexpr double temperatureSpacingKelvin = 50.;
using CrystalTable = std::array<double, pressureIntervals + 1>;

Compression integrateStrip(double density, double firstDensity, double secondDensity, double firstPressure,
                           double firstEnergy) noexcept {
    const double change = (density - firstDensity) / (density * firstDensity);
    const double rise = pressureSpacingPascals * change * firstDensity * secondDensity / (secondDensity - firstDensity);
    return {firstEnergy + change * (firstPressure + .5 * rise), firstPressure + rise};
}

Compression solidPrimitive(double density) noexcept {
    static const auto densities = [] {
        CrystalTable values{};
        for (std::size_t index = 0; index < values.size(); ++index) {
            values[index] = pyrolite::solidDensityKilogramsPerCubicMeter(
                                static_cast<double>(index) * pressureSpacingPascals, referenceTemperatureKelvin)
                                .value_or(std::numeric_limits<double>::quiet_NaN());
        }
        return values;
    }();
    static const auto intercepts = [] {
        CrystalTable values{};
        for (std::size_t index = 0; index < pressureIntervals; ++index) {
            const double pressure = static_cast<double>(index) * pressureSpacingPascals;
            const double warmerDensity =
                pyrolite::solidDensityKilogramsPerCubicMeter(pressure + .5 * pressureSpacingPascals,
                                                             referenceTemperatureKelvin + temperatureSpacingKelvin)
                    .value_or(std::numeric_limits<double>::quiet_NaN());
            const double decline = .5 * (densities[index] + densities[index + 1]) - warmerDensity;
            values[index] = pressure - referenceTemperatureKelvin * decline / temperatureSpacingKelvin *
                                           pressureSpacingPascals / (densities[index + 1] - densities[index]);
        }
        return values;
    }();
    static const auto energies = [] {
        CrystalTable values{};
        for (std::size_t index = 0; index < pressureIntervals; ++index) {
            values[index + 1] = integrateStrip(densities[index + 1], densities[index], densities[index + 1],
                                               intercepts[index], values[index])
                                    .energyJoulesPerKilogram;
        }
        return values;
    }();
    // Extend the first strip to hot, thermally expanded crystals below the
    // 300 K density. This primitive does not authorize tensile states.
    const auto upper = std::upper_bound(densities.begin() + 1, densities.end() - 1, density);
    const auto index = static_cast<std::size_t>(upper - densities.begin() - 1);
    return integrateStrip(density, densities[index], densities[index + 1], intercepts[index], energies[index]);
}
} // namespace

Compression crystalCompression(double density) noexcept {
    static const double reference =
        solidPrimitive(pyrolite::solidDensityKilogramsPerCubicMeter(0., referenceSolidusKelvin)
                           .value_or(std::numeric_limits<double>::quiet_NaN()))
            .energyJoulesPerKilogram;
    const auto value = solidPrimitive(density);
    return {value.energyJoulesPerKilogram - reference, value.pressureInterceptPascals};
}

double meltCompressionEnergy(double density) noexcept {
    static const double reference =
        meltPrimitive(pyrolite::meltDensityKilogramsPerCubicMeter(0., referenceLiquidusKelvin)
                          .value_or(std::numeric_limits<double>::quiet_NaN()));
    return meltPrimitive(density) - reference;
}

} // namespace derivean::simulation::magma
