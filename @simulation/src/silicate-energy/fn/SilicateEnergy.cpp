#include "silicate-energy/fn/SilicateEnergy.hpp"

#include "magma/fn/LocalSilicate.hpp"
#include "pyrolite/fn/LiquidState.hpp"
#include "pyrolite/fn/SolidDensity.hpp"
#include "silicate-energy/fn/SilicateResponse.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::magma {
namespace {

constexpr double pressureLimit = 140.e9;
constexpr double temperatureLimit = pyrolite::maximumLiquidTemperatureKelvin;

double liquidFraction(const MeltingInterval& range, double temperature) noexcept {
    return std::clamp((temperature - range.solidusKelvin) / (range.liquidusKelvin - range.solidusKelvin), 0., 1.);
}

std::optional<SilicateState> reading(double pressure, double temperature, double fraction,
                                     const SilicateResponse& response) noexcept {
    // At fixed entropy du = −p dv. Invert the same (v,u) Jacobian used for
    // reconstruction to obtain (dp/dρ) at fixed entropy, including melting.
    const double determinant = responseDeterminant(response);
    const double speedSquared = (response.energyTemperature + pressure * response.volumeTemperature) * response.volume *
                                response.volume / determinant;
    if (!(response.volumePressure < 0. && determinant > 0. && speedSquared > 0. && std::isfinite(speedSquared))) {
        return {};
    }
    return SilicateState{
        pressure, temperature, fraction, 1. / response.volume, response.energy, std::sqrt(speedSquared)};
}

std::optional<SilicateState> recoverMelt(double density, double energy) noexcept {
    const double temperature =
        referenceLiquidusKelvin + (energy - liquidusEnthalpyJoulesPerKilogram - meltCompressionEnergy(density)) /
                                      interior::constantVolumeHeatCapacityJoulesPerKilogramKelvin;
    if (!(temperature >= pyrolite::minimumLiquidTemperatureKelvin && temperature <= temperatureLimit)) {
        return {};
    }
    const auto properties = interior::evaluateMelt(density, temperature);
    const double pressure = std::clamp(properties.pressurePascals, 0., pressureLimit);
    const double pressureRoundoff =
        64. * std::numeric_limits<double>::epsilon() * properties.isothermalBulkModulusPascals;
    const auto range = meltingInterval(pressure);
    if (!range || !(std::abs(pressure - properties.pressurePascals) <= pressureRoundoff &&
                    properties.isothermalBulkModulusPascals > 0. &&
                    temperature >= range->liquidusKelvin * (1. - silicateInversionTolerance))) {
        return {};
    }
    return SilicateState{pressure, std::max(temperature, range->liquidusKelvin),
                         1.,       density,
                         energy,   std::sqrt(properties.adiabaticBulkModulusPascals / density)};
}

double error(const SilicateResponse& response, double density, double energy) noexcept {
    return std::max(std::abs(response.volume * density - 1.),
                    std::abs(response.energy - energy) / std::max(std::abs(energy), liquidusEnthalpyJoulesPerKilogram));
}

std::optional<SilicateState> recoverCrystal(double density, double energy) noexcept {
    // At fixed density a pure crystal has an explicit temperature.
    const double temperature = referenceSolidusKelvin + (energy - crystalCompression(density).energyJoulesPerKilogram) /
                                                            specificHeatJoulesPerKilogramKelvin;
    const double bounded = std::clamp(temperature, 300., meltingInterval(pressureLimit)->solidusKelvin);
    if (!(std::abs(temperature - bounded) <= silicateInversionTolerance * referenceLiquidusKelvin)) {
        return {};
    }
    // Density is piecewise linear at fixed temperature in SolidDensity.cpp.
    const auto sample = [&](unsigned index) {
        return *pyrolite::solidDensityKilogramsPerCubicMeter(index * 1.e8, bounded);
    };
    unsigned lower = 0, upper = 1400;
    while (upper - lower > 1) {
        const auto middle = std::midpoint(lower, upper);
        (sample(middle) < density ? lower : upper) = middle;
    }
    const double first = sample(lower);
    const double pressure = (lower + std::clamp((density - first) / (sample(upper) - first), 0., 1.)) * 1.e8;
    const double solidus = meltingInterval(pressure)->solidusKelvin;
    const auto response = silicateResponse(pressure, std::min(bounded, solidus), 0., density);
    if (!response || error(*response, density, energy) > silicateInversionTolerance) {
        return {};
    }
    return reading(pressure, std::min(bounded, solidus), 0., *response);
}

std::optional<SilicateState> recover(double density, double energy, double pressure, double temperature) noexcept {
    for (unsigned iteration = 0; iteration < 22; ++iteration) {
        const auto range = meltingInterval(pressure);
        if (!range || !(temperature >= 300. && temperature <= temperatureLimit)) {
            return {};
        }
        const double fraction = liquidFraction(*range, temperature);
        const auto response = silicateResponse(pressure, temperature, fraction, density);
        if (!response) {
            return {};
        }
        const double residual = error(*response, density, energy);
        if (residual <= silicateInversionTolerance) {
            // At the melting boundary use the pure-phase derivative if
            // that branch reproduces both inputs within the same tolerance.
            if (fraction > 0. && fraction < std::sqrt(silicateInversionTolerance)) {
                if (const auto solid = recoverCrystal(density, energy)) {
                    return solid;
                }
            }
            return reading(pressure, temperature, fraction, *response);
        }
        const double determinant = responseDeterminant(*response);
        if (!(determinant > 0.)) {
            return {};
        }
        const double energyResidual = energy - response->energy;
        const double volumeResidual = 1. / density - response->volume;
        const double pressureChange =
            (response->volumeTemperature * energyResidual - response->energyTemperature * volumeResidual) / determinant;
        const double temperatureChange =
            (response->energyPressure * volumeResidual - response->volumePressure * energyResidual) / determinant;
        const double trialPressure = std::clamp(pressure + pressureChange, 0., pressureLimit);
        double trialTemperature = std::clamp(temperature + temperatureChange, 300., temperatureLimit);
        if (trialTemperature < pyrolite::minimumLiquidTemperatureKelvin &&
            trialTemperature > meltingInterval(trialPressure)->solidusKelvin) {
            // Interrupted low-pressure branch. The next trial must sample
            // a defined liquid density. The residual still has to vanish.
            trialTemperature = pyrolite::minimumLiquidTemperatureKelvin;
        }
        if (trialPressure == pressure && trialTemperature == temperature) {
            return {};
        }
        pressure = trialPressure;
        temperature = trialTemperature;
    }
    return {};
}

} // namespace

std::optional<SilicateState> silicateAtPressure(double pressure, double temperature) noexcept {
    const auto interval = meltingInterval(pressure);
    if (!interval || !(temperature >= 300. && temperature <= temperatureLimit)) {
        return {};
    }
    const double fraction = liquidFraction(*interval, temperature);
    const auto response = silicateResponse(pressure, temperature, fraction, 0.);
    return response ? reading(pressure, temperature, fraction, *response) : std::nullopt;
}

std::optional<SilicateState> silicateAtEnergy(double density, double energy, double pressureEstimate,
                                              double temperatureEstimate) noexcept {
    // BM3 has another positive-modulus root far below the compressed
    // branch. Bound all phases by the lightest liquid and densest solid
    // in the supported table, leaving room for inverse-volume rounding.
    static const double minimumDensity = pyrolite::meltDensityKilogramsPerCubicMeter(0., temperatureLimit)
                                             .value_or(std::numeric_limits<double>::quiet_NaN()) *
                                         (1. - silicateInversionTolerance);
    static const double maximumDensity = pyrolite::solidDensityKilogramsPerCubicMeter(pressureLimit, 300.)
                                             .value_or(std::numeric_limits<double>::quiet_NaN()) *
                                         (1. + silicateInversionTolerance);
    if (!(std::isfinite(energy) && density >= minimumDensity && density <= maximumDensity)) {
        return {};
    }
    if (const auto melt = recoverMelt(density, energy)) {
        return melt;
    }
    if (const auto estimate = recover(density, energy, pressureEstimate, temperatureEstimate)) {
        return estimate;
    }

    if (const auto solid = recoverCrystal(density, energy)) {
        return solid;
    }

    // A transfer can make the ambient estimate arbitrarily bad. Bracket
    // mixed states on the target isochore. Increasing pressure raises energy
    // along the branch with positive expansivity and heat capacity.
    double lower = 0., upper = pressureLimit;
    for (unsigned iteration = 0; iteration < 48; ++iteration) {
        const double pressure = std::midpoint(lower, upper);
        const auto range = *meltingInterval(pressure);
        const double coldest = std::max(range.solidusKelvin, pyrolite::minimumLiquidTemperatureKelvin);
        const double hottest = range.liquidusKelvin;
        const auto cold = silicateResponse(pressure, coldest, liquidFraction(range, coldest), density);
        const auto hot = silicateResponse(pressure, hottest, 1., density);
        if (!cold || !hot) {
            return {};
        }
        if (cold->volume * density >= 1.) {
            lower = pressure;
            continue;
        }
        if (hot->volume * density <= 1.) {
            upper = pressure;
            continue;
        }
        double temperature = std::lerp(coldest, hottest, (1. / density - cold->volume) / (hot->volume - cold->volume));
        for (unsigned inversion = 0; inversion < 8; ++inversion) {
            const auto response = silicateResponse(pressure, temperature, liquidFraction(range, temperature), density);
            if (!response || !(response->volumeTemperature > 0.)) {
                return {};
            }
            if (std::abs(response->volume * density - 1.) < 1.e-10) {
                if (const auto mixed = recover(density, energy, pressure, temperature)) {
                    return mixed;
                }
                (response->energy < energy ? lower : upper) = pressure;
                break;
            }
            temperature = std::clamp(temperature + (1. / density - response->volume) / response->volumeTemperature,
                                     coldest, hottest);
        }
    }
    return {};
}
} // namespace derivean::simulation::magma
