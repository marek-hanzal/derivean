#include "silicate-energy/fn/SilicateResponse.hpp"
#include "magma/fn/LocalSilicate.hpp"
#include "pyrolite/fn/LiquidState.hpp"
#include "pyrolite/fn/SolidDensity.hpp"
#include <algorithm>

namespace derivean::simulation::magma {
namespace {

std::optional<SilicateResponse> meltResponse(double pressure, double temperature, double densityEstimate) noexcept {
    const auto density = pyrolite::meltDensityKilogramsPerCubicMeter(pressure, temperature, densityEstimate);
    if (!density) {
        return {};
    }
    const auto properties = interior::evaluateMelt(*density, temperature);
    const double volume = 1. / *density;
    const double intercept = pressure - properties.pressureDerivativePascalsPerKelvin * temperature;
    const double volumePressure = -volume / properties.isothermalBulkModulusPascals;
    const double volumeTemperature = properties.thermalExpansionPerKelvin * volume;
    return SilicateResponse{volume,
                            meltEnergy(temperature, meltCompressionEnergy(*density)),
                            volumePressure,
                            volumeTemperature,
                            -intercept * volumePressure,
                            interior::constantVolumeHeatCapacityJoulesPerKilogramKelvin -
                                intercept * volumeTemperature};
}

std::optional<SilicateResponse> crystalResponse(double pressure, double temperature) noexcept {
    using pyrolite::solidDensityKilogramsPerCubicMeter;
    const auto density = solidDensityKilogramsPerCubicMeter(pressure, temperature);
    if (!density) {
        return {};
    }
    // Bilinear table. Difference to the farther endpoint in the same interval.
    const auto distance = [](double position, double spacing, double boundary) {
        if (position == boundary) {
            return -spacing;
        }
        const double lower = std::floor(position / spacing) * spacing;
        return lower - position + (position - lower < .5 * spacing ? spacing : 0.);
    };
    const double pressureChange = distance(pressure, 1.e8, 140.e9);
    const double temperatureChange =
        distance(temperature, 50., pressure < 70.e9 ? pyrolite::maximumSolidTableTemperatureKelvin : 5500.);
    const auto compressed = solidDensityKilogramsPerCubicMeter(pressure + pressureChange, temperature);
    const auto warmed = solidDensityKilogramsPerCubicMeter(pressure, temperature + temperatureChange);
    if (!compressed || !warmed) {
        return {};
    }
    const double volume = 1. / *density;
    const double volumePressure = volume * volume * (*density - *compressed) / pressureChange;
    const double volumeTemperature = volume * volume * (*density - *warmed) / temperatureChange;
    const auto compression = crystalCompression(*density);
    const double intercept = compression.pressureInterceptPascals;
    return SilicateResponse{volume,
                            compression.energyJoulesPerKilogram +
                                specificHeatJoulesPerKilogramKelvin * (temperature - referenceSolidusKelvin),
                            volumePressure,
                            volumeTemperature,
                            -intercept * volumePressure,
                            specificHeatJoulesPerKilogramKelvin - intercept * volumeTemperature};
}

} // namespace

std::optional<SilicateResponse> silicateResponse(double pressure, double temperature, double fraction,
                                                 double densityEstimate) noexcept {
    if (fraction == 1.) {
        return meltResponse(pressure, temperature, densityEstimate);
    }
    const auto crystal = crystalResponse(pressure, temperature);
    if (!crystal || fraction == 0.) {
        return crystal;
    }
    const auto liquid = meltResponse(pressure, temperature, densityEstimate);
    if (!liquid) {
        return {};
    }
    // Differentiate the #433 lever rule, including the pressure dependence of
    // both boundaries. Only evaluate the active mass fractions.
    const auto limits = *meltingInterval(pressure);
    const double width = limits.liquidusKelvin - limits.solidusKelvin;
    const double pressureStep = pressure > 140.e9 - 1000. ? -1000. : 1000.;
    const auto shifted = *meltingInterval(pressure + pressureStep);
    const double fractionPressure = std::lerp(limits.solidusKelvin - shifted.solidusKelvin,
                                              limits.liquidusKelvin - shifted.liquidusKelvin, fraction) /
                                    (pressureStep * width);
    const auto average = [&](double SilicateResponse::* quantity) {
        return std::lerp((*crystal).*quantity, (*liquid).*quantity, fraction);
    };
    const double volumeChange = liquid->volume - crystal->volume;
    const double energyChange = liquid->energy - crystal->energy;
    return SilicateResponse{average(&SilicateResponse::volume),
                            average(&SilicateResponse::energy),
                            average(&SilicateResponse::volumePressure) + volumeChange * fractionPressure,
                            average(&SilicateResponse::volumeTemperature) + volumeChange / width,
                            average(&SilicateResponse::energyPressure) + energyChange * fractionPressure,
                            average(&SilicateResponse::energyTemperature) + energyChange / width};
}

} // namespace derivean::simulation::magma
