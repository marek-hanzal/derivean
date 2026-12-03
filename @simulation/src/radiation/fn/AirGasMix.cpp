#include "radiation/fn/AirThermodynamics.hpp"

#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::radiation {
const double AirColumnGas::StandardDryColumnKgM2 = StandardColumnPressurePa / physics::Gravity;

namespace {

constexpr double MolarGasConstant = 8.31446261815324; // J/(mol K)
constexpr double NitrogenR = MolarGasConstant / 0.028014;
constexpr double CarbonDioxideR = MolarGasConstant / 0.04401;
constexpr double OxygenR = MolarGasConstant / 0.031998;
constexpr double SteamR = MolarGasConstant / 0.018015;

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

AirGasHeatCapacities airGasHeatCapacities(const AirColumnGas& gas, double kelvin) {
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
    return {dryCp, vaporCp};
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

} // namespace derivean::radiation
