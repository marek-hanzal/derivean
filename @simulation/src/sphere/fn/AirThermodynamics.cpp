// Cohesive moist-air mixture thermodynamics & IAPWS saturation Hermite tables (335 lines).
#include "sphere/fn/AirThermodynamics.hpp"

#include "core/fn/Exact.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::sim {
const double AirColumnGas::StandardDryColumnKgM2 = StandardColumnPressurePa / physics::Gravity;

namespace {

constexpr double MolarGasConstant = 8.31446261815324; // J/(mol K)
constexpr double NitrogenR = MolarGasConstant / 0.028014;
constexpr double CarbonDioxideR = MolarGasConstant / 0.04401;
constexpr double OxygenR = MolarGasConstant / 0.031998;
constexpr double SteamR = MolarGasConstant / 0.018015;
constexpr double TripleKelvin = 273.16;
constexpr double TriplePressurePa = 611.657;

// NASA/TP-2002-211556 (McBride et al. 2002), Eq. 1 and CEA thermo.inp, credits/atmosphere.md.
// Only the seven Cp/R coefficients from each of the 200–1000 K and
// 1000–6000 K gas-phase intervals are needed. Use WaterPhase molar masses.
struct GasHeatCapacity {
    std::array<double, 7> low, high;
};

constexpr GasHeatCapacity NitrogenCp{
    {2.210371497e4, -3.818461820e2, 6.082738360, -8.530914410e-3,
     1.384646189e-5, -9.625793620e-9, 2.519705809e-12},
    {5.877124060e5, -2.239249073e3, 6.066949220, -6.139685500e-4,
     1.491806679e-7, -1.923105485e-11, 1.061954386e-15}
};
constexpr GasHeatCapacity CarbonDioxideCp{
    {4.943650540e4, -6.264116010e2, 5.301725240, 2.503813816e-3,
     -2.127308728e-7, -7.689988780e-10, 2.849677801e-13},
    {1.176962419e5, -1.788791477e3, 8.291523190, -9.223156780e-5,
     4.863676880e-9, -1.891053312e-12, 6.330036590e-16}
};
constexpr GasHeatCapacity OxygenCp{
    {-3.425563420e4, 4.847000970e2, 1.119010961, 4.293889240e-3,
     -6.836300520e-7, -2.023372700e-9, 1.039040018e-12},
    {-1.037939022e6, 2.344830282e3, 1.819732036, 1.267847582e-3,
     -2.188067988e-7, 2.053719572e-11, -8.193467050e-16}
};
constexpr GasHeatCapacity SteamCp{
    {-3.947960830e4, 5.755731020e2, 9.317826530e-1, 7.222712860e-3,
     -7.342557370e-6, 4.955043490e-9, -1.336933246e-12},
    {1.034972096e6, -2.412698562e3, 4.646110780, 2.291998307e-3,
     -6.836830480e-7, 9.426468930e-11, -4.822380530e-15}
};

double evalHeatCapacityCoeffs(const std::array<double, 7>& a, double kelvin, double inverseKelvin) {
    const double inverseTerms = std::fma(a[0], inverseKelvin, a[1]) * inverseKelvin;
    const double positiveTerms = std::fma(kelvin, std::fma(kelvin, std::fma(kelvin,
        std::fma(kelvin, a[6], a[5]), a[4]), a[3]), a[2]);
    return inverseTerms + positiveTerms;
}

double specificHeat(const GasHeatCapacity& gas, double gasConstant, double kelvin, double inverseKelvin) {
    const auto& a = kelvin < 1000.0 ? gas.low : gas.high;
    return gasConstant * evalHeatCapacityCoeffs(a, kelvin, inverseKelvin);
}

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

AirColumnGas airColumnGas(DryGasColumn dry) {
    const auto pressure = gasPressures(dry, 0.0);
    AirColumnGas gas{
        pressure.totalPa / physics::Gravity,
        SteamR / pressure.waterWeightToPartial,
        dry.carbonWeightPa / pressure.totalPa,
        dry.oxygenWeightPa / pressure.totalPa,
    };
    const double nitrogen = 1.0 - gas.carbonMassFraction - gas.oxygenMassFraction;
    const double wN2 = nitrogen * NitrogenR;
    const double wCo2 = gas.carbonMassFraction * CarbonDioxideR;
    const double wO2 = gas.oxygenMassFraction * OxygenR;
    for (size_t k = 0; k < 7; ++k) {
        gas.dryCpLow[k] = wN2 * NitrogenCp.low[k] + wCo2 * CarbonDioxideCp.low[k] + wO2 * OxygenCp.low[k];
        gas.dryCpHigh[k] = wN2 * NitrogenCp.high[k] + wCo2 * CarbonDioxideCp.high[k] + wO2 * OxygenCp.high[k];
    }
    gas.cachedCarbonMassFraction = gas.carbonMassFraction;
    gas.cachedOxygenMassFraction = gas.oxygenMassFraction;
    gas.hasDryCpCoeffs = true;
    return gas;
}

AirThermalBasis airThermalBasisAt(const AirColumnGas& gas, double kelvin) {
    const double fitKelvin = std::clamp(kelvin, 200.0, 6000.0);
    const double inverseFitKelvin = 1.0 / fitKelvin;
    double dryCp;
    if (gas.hasDryCpCoeffs && gas.carbonMassFraction == gas.cachedCarbonMassFraction
        && gas.oxygenMassFraction == gas.cachedOxygenMassFraction) {
        dryCp = evalHeatCapacityCoeffs(fitKelvin < 1000.0 ? gas.dryCpLow : gas.dryCpHigh, fitKelvin, inverseFitKelvin);
    } else {
        const double nitrogen = 1.0 - gas.carbonMassFraction - gas.oxygenMassFraction;
        dryCp = nitrogen * specificHeat(NitrogenCp, NitrogenR, fitKelvin, inverseFitKelvin)
            + gas.carbonMassFraction * specificHeat(CarbonDioxideCp, CarbonDioxideR, fitKelvin, inverseFitKelvin)
            + gas.oxygenMassFraction * specificHeat(OxygenCp, OxygenR, fitKelvin, inverseFitKelvin);
    }
    const double vaporCp = specificHeat(SteamCp, SteamR, fitKelvin, inverseFitKelvin);
    const auto saturation = waterSaturation(kelvin, true);
    return {dryCp, vaporCp, saturation.pressurePa, saturation.logTemperatureSlope, saturation.latentJkg};
}

double airSaturationVaporKgM2(const AirColumnGas& gas, double pressurePa, double kelvin) {
    return airVaporAtPartialPressureKgM2(gas, pressurePa, waterSaturation(kelvin).pressurePa);
}

double airVaporAtPartialPressureKgM2(const AirColumnGas& gas, double pressurePa, double vaporPa) {
    if (vaporPa >= pressurePa) return std::numeric_limits<double>::infinity();
    return gas.dryKgM2 * (gas.dryGasConstantJkgK / SteamR) * (vaporPa / (pressurePa - vaporPa));
}

double airDensityKgM3(const AirColumnGas& gas, double pressurePa, double kelvin, double vaporKgM2) {
    const double q = vaporKgM2 / (gas.dryKgM2 + vaporKgM2);
    const double gasConstant = std::fma(q, SteamR - gas.dryGasConstantJkgK, gas.dryGasConstantJkgK);
    return pressurePa / (gasConstant * kelvin);
}

AirPointThermodynamics airPointThermodynamicsAt(const AirColumnGas& gas, const AirThermalBasis& basis,
                                               double pressurePa, double kelvin, double vaporKgM2) {
    const double q = vaporKgM2 / (gas.dryKgM2 + vaporKgM2);
    const double gasConstant = std::fma(q, SteamR - gas.dryGasConstantJkgK, gas.dryGasConstantJkgK);
    const double vaporPressure = pressurePa * (q * SteamR / gasConstant);
    const double heatCapacity = std::fma(q, basis.vaporCpJkgK - basis.dryCpJkgK, basis.dryCpJkgK);
    const double dryLapse = physics::Gravity / heatCapacity;

    double saturatedLapse = dryLapse;
    if (basis.saturationPressurePa < pressurePa) {
        const double dryPressurePa = pressurePa - basis.saturationPressurePa;
        const double saturatedWater = gas.dryGasConstantJkgK * basis.saturationPressurePa;
        const double qs = saturatedWater / (saturatedWater + SteamR * dryPressurePa);
        const double rs = std::fma(qs, SteamR - gas.dryGasConstantJkgK, gas.dryGasConstantJkgK);
        const double cps = std::fma(qs, basis.vaporCpJkgK - basis.dryCpJkgK, basis.dryCpJkgK);
        // Ding & Pierrehumbert (2016), Eq. 12, credits/atmosphere.md. Keep
        // the IAPWS slope d ln(e_s)/d ln(T) separately from latent heat.
        // Multiplying through by dry mole fraction regularizes steam dominance.
        const double dryMoles = dryPressurePa / pressurePa;
        const double latentSlope = basis.saturationLatentJkg * qs / kelvin;
        const double logPressureSlope = (rs * dryMoles + latentSlope) /
                                       (cps * dryMoles + latentSlope * basis.saturationLogTemperatureSlope);
        saturatedLapse = physics::Gravity * logPressureSlope / rs;
    }
    return {pressurePa / (gasConstant * kelvin), gasConstant, heatCapacity, vaporPressure,
            airVaporAtPartialPressureKgM2(gas, pressurePa, basis.saturationPressurePa),
            vaporPressure / basis.saturationPressurePa,
            dryLapse, saturatedLapse, basis.saturationLatentJkg};
}

AirPointThermodynamics airPointThermodynamics(const AirColumnGas& gas, double pressurePa,
                                             double kelvin, double vaporKgM2) {
    return airPointThermodynamicsAt(gas, airThermalBasisAt(gas, kelvin), pressurePa, kelvin, vaporKgM2);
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

} // namespace derivean::sim
