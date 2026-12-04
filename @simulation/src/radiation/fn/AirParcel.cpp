#include "radiation/fn/AirThermodynamics.hpp"

#include "core/fn/Exact.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::radiation {
namespace {

constexpr double MolarGasConstant = 8.31446261815324; // J/(mol K)
constexpr double SteamR = MolarGasConstant / 0.018015;
constexpr double TripleKelvin = 273.16;
constexpr double TriplePressurePa = 611.657;

struct SaturationSample {
    double logPressure;
    double logPressurePerKelvin;
    double latentJkg;
};

struct Saturation {
    double pressurePa;
    double logTemperatureSlope;
    double latentJkg;
};

// IAPWS R14-08(2011), Eq. 6, credits/atmosphere.md. Use Clausius–Clapeyron
// with negligible ice volume and ideal gas at the sublimation pressure.
SaturationSample iceSaturation(double kelvin) {
    constexpr std::array coefficients{-21.2144006, 27.3203819, -6.10598130};
    constexpr std::array exponents{0.00333333333, 1.20666667, 1.70333333};
    double logPressure = core::exact::log(TriplePressurePa), slope = 0.0;
    const double reduced = kelvin / TripleKelvin;
    for (size_t i = 0; i < coefficients.size(); ++i) {
        const double exponent = exponents[i] - 1.0;
        const double term = coefficients[i] * core::exact::pow(reduced, exponent);
        logPressure += term;
        slope += exponent * term;
    }
    return {logPressure, slope / kelvin, SteamR * kelvin * slope};
}

double logLiquidPressure(double kelvin) {
    const double pressure = kelvin < WaterCriticalKelvin
        ? waterPhaseAt(kelvin, WaterCriticalPressurePa).vaporPa : WaterCriticalPressurePa;
    return core::exact::log(pressure);
}

SaturationSample liquidSaturation(double kelvin) {
    constexpr double differenceK = 1.0e-4;
    const double lo = std::max(TripleKelvin, kelvin - differenceK);
    const double hi = std::min(WaterCriticalKelvin, kelvin + differenceK);
    const double slope = (logLiquidPressure(hi) - logLiquidPressure(lo)) / (hi - lo);
    return {logLiquidPressure(kelvin), slope, waterVaporisationHeat(kelvin)};
}

template<size_t Size, class Sample>
std::array<SaturationSample, Size> sampleSaturation(double minimum, double maximum, Sample sample) {
    std::array<SaturationSample, Size> values;
    const double span = maximum - minimum;
    const double invSpan = 1.0 / double(Size - 1);
    for (size_t i = 0; i < Size; ++i)
        values[i] = sample(std::fma(double(i) * invSpan, span, minimum));
    return values;
}

template<size_t Size>
Saturation saturationAt(const std::array<SaturationSample, Size>& values,
                        double minimum, double maximum, double kelvin) {
    const double samplesPerKelvin = double(Size - 1) / (maximum - minimum);
    const double position = (std::clamp(kelvin, minimum, maximum) - minimum) * samplesPerKelvin;
    const size_t lower = std::min(size_t(position), Size - 2);
    const double share = position - double(lower);
    const auto& a = values[lower];
    const auto& b = values[lower + 1];
    // A Hermite segment in log pressure gives the pseudoadiabat the
    // derivative of its own smooth interpolated saturation pressure.
    const double average = (b.logPressure - a.logPressure) * samplesPerKelvin;
    const double quadratic = 3.0 * average - 2.0 * a.logPressurePerKelvin - b.logPressurePerKelvin;
    const double cubic = a.logPressurePerKelvin + b.logPressurePerKelvin - 2.0 * average;
    const double logPressure = a.logPressure + (share / samplesPerKelvin) *
        (a.logPressurePerKelvin + share * (quadratic + share * cubic));
    const double slope = a.logPressurePerKelvin + share * (2.0 * quadratic + 3.0 * share * cubic);
    return {core::exact::exp(logPressure), kelvin * slope,
            std::fma(share, b.latentJkg - a.latentJkg, a.latentJkg)};
}

template<size_t Size>
double saturationLogSlopeAt(const std::array<SaturationSample, Size>& values,
                            double minimum, double maximum, double kelvin) {
    const double samplesPerKelvin = double(Size - 1) / (maximum - minimum);
    const double position = (std::clamp(kelvin, minimum, maximum) - minimum) * samplesPerKelvin;
    const size_t lower = std::min(size_t(position), Size - 2);
    const double share = position - double(lower);
    const auto& a = values[lower];
    const auto& b = values[lower + 1];
    const double average = (b.logPressure - a.logPressure) * samplesPerKelvin;
    const double quadratic = 3.0 * average - 2.0 * a.logPressurePerKelvin - b.logPressurePerKelvin;
    const double cubic = a.logPressurePerKelvin + b.logPressurePerKelvin - 2.0 * average;
    const double slope = a.logPressurePerKelvin + share * (2.0 * quadratic + 3.0 * share * cubic);
    return kelvin * slope;
}

constexpr double MinimumIceKelvin = 50.0;
constexpr size_t LiquidSaturationSize = 750;

const std::array<SaturationSample, 448>& iceSaturationTable() {
    static const auto ice = sampleSaturation<448>(MinimumIceKelvin, TripleKelvin, iceSaturation);
    return ice;
}

const std::array<SaturationSample, LiquidSaturationSize>& liquidSaturationTable() {
    static const auto liquid = sampleSaturation<LiquidSaturationSize>(TripleKelvin, WaterCriticalKelvin, liquidSaturation);
    return liquid;
}

Saturation waterSaturation(double kelvin, bool preciseLatent = false) {
    if (kelvin >= WaterCriticalKelvin)
        return {std::numeric_limits<double>::infinity(), 0.0, 0.0};
    // Sample log pressure on both sides of the triple point so the latent
    // heat of fusion remains in the ice/steam contrast. Both tables are
    // immutable after initialization and need only one exp per query.
    if (kelvin < TripleKelvin) {
        return saturationAt(iceSaturationTable(), MinimumIceKelvin, TripleKelvin, std::max(MinimumIceKelvin, kelvin));
    }
    const auto& liquid = liquidSaturationTable();
    auto state = saturationAt(liquid, TripleKelvin, WaterCriticalKelvin, kelvin);
    // The latent heat tends to zero with a singular derivative at critical.
    // Use the original phase value within the last interpolation interval.
    constexpr double criticalInterval = (WaterCriticalKelvin - TripleKelvin) / (LiquidSaturationSize - 1);
    if (preciseLatent && kelvin > WaterCriticalKelvin - criticalInterval)
        state.latentJkg = waterVaporisationHeat(kelvin);
    return state;
}

double waterSaturationLogSlope(double kelvin) {
    if (kelvin >= WaterCriticalKelvin) return 0.0;
    if (kelvin < TripleKelvin)
        return saturationLogSlopeAt(iceSaturationTable(), MinimumIceKelvin, TripleKelvin, std::max(MinimumIceKelvin, kelvin));
    return saturationLogSlopeAt(liquidSaturationTable(), TripleKelvin, WaterCriticalKelvin, kelvin);
}

} // namespace

AirThermalBasis airThermalBasisAt(const AirColumnGas& gas, double kelvin) {
    const auto cp = airGasHeatCapacities(gas, kelvin);
    const auto saturation = waterSaturation(kelvin, true);
    return {cp.dryCpJkgK, cp.vaporCpJkgK, saturation.pressurePa, saturation.logTemperatureSlope, saturation.latentJkg};
}

double airSaturationVaporKgM2(const AirColumnGas& gas, double pressurePa, double kelvin) {
    return airVaporAtPartialPressureKgM2(gas, pressurePa, waterSaturation(kelvin).pressurePa);
}

double diluteSurfaceVapourFromSlope(const AirColumnGas& gas, double logTemperatureSlope,
                                    double lapse, double activeVapourKgM2) {
    if (activeVapourKgM2 <= 0.0 || lapse <= 0.0 || logTemperatureSlope <= 0.0) return activeVapourKgM2;
    const double heightRatio = gas.dryGasConstantJkgK * lapse * (logTemperatureSlope - 1.0) / physics::Gravity;
    return activeVapourKgM2 * std::max(1.0, heightRatio);
}

double diluteSurfaceVapourKgM2(const AirColumnGas& gas, double kelvin, double lapse, double activeVapourKgM2) {
    if (activeVapourKgM2 <= 0.0 || lapse <= 0.0 || kelvin >= WaterCriticalKelvin) return activeVapourKgM2;
    // At constant relative humidity, rho_v is proportional to e_sat(T)/T.
    // Linearize its logarithm at the surface (IAPWS, credits/atmosphere.md)
    // and integrate the resulting density scale height. Compare with R_d*T/g
    // for the equivalent mixed mass without changing the water inventory.
    return diluteSurfaceVapourFromSlope(gas, waterSaturationLogSlope(kelvin), lapse, activeVapourKgM2);
}

double airPressureAtHeight(double groundPressurePa, double groundKelvin, double gasConstantJkgK,
                           double lapseKelvinPerM, double heightM, double tropopauseKelvin) {
    double lapseHeightM = heightM;
    double isothermalLogPressure = 0.0;
    if (heightM > 0.0 && lapseKelvinPerM > 0.0 && tropopauseKelvin > 0.0) {
        const double floorKelvin = std::min(groundKelvin, tropopauseKelvin);
        const double transitionM = (groundKelvin - floorKelvin) / lapseKelvinPerM;
        lapseHeightM = std::min(heightM, transitionM);
        isothermalLogPressure = -physics::Gravity * (heightM - lapseHeightM) / (gasConstantJkgK * floorKelvin);
    }

    const double delta = -lapseKelvinPerM * lapseHeightM / groundKelvin;
    if (delta <= -1.0) return 0.0;
    // Integrate dp/p = -g dz/(R T). The log1p ratio has an isothermal
    // limit of one and avoids cancellation for very small lapse or height.
    const double integral = delta == 0.0 ? lapseHeightM : lapseHeightM * (core::exact::log1p(delta) / delta);
    return groundPressurePa * core::exact::exp(isothermalLogPressure - physics::Gravity * integral / (gasConstantJkgK * groundKelvin));
}

double airTemperatureAtHeight(double groundKelvin, double lapseKelvinPerM,
                              double heightM, double tropopauseKelvin) {
    return std::max(std::min(groundKelvin, tropopauseKelvin), groundKelvin - lapseKelvinPerM * heightM);
}

double groundPressureFromDatum(double datumPressurePa, double groundKelvin, double gasConstantJkgK,
                               double lapseKelvinPerM, double groundAboveDatumM, double tropopauseKelvin) {
    return datumPressurePa / airPressureAtHeight(1.0, groundKelvin, gasConstantJkgK, lapseKelvinPerM,
                                                 -groundAboveDatumM, tropopauseKelvin);
}

EnvironmentalAirState environmentalAirState(DryGasColumn dry, double surfacePressurePa,
                                            double surfaceKelvin, bool hasWater) {
    const AirColumnGas gas = airColumnGas(dry);
    const double surfPa = std::max(1.0, surfacePressurePa);
    const double surfK = std::max(150.0, surfaceKelvin);
    const double vaporKgM2 = hasWater ? MeanSurfaceRelativeHumidity * airSaturationVaporKgM2(gas, surfPa, surfK) : 0.0;
    const AirPointThermodynamics thermo = airPointThermodynamics(gas, surfPa, surfK, std::isfinite(vaporKgM2) ? vaporKgM2 : 0.0);
    const double lapse = hasWater ? thermo.pseudoadiabatKelvinPerM : thermo.dryLapseKelvinPerM;
    return {gas, thermo, lapse};
}

} // namespace derivean::radiation
