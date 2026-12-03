// Water saturation curve, boiling point, dry/moist enthalpy and atmosphere-ocean
// phase partitioning share one thermodynamic owner (325 lines).
#include "sphere/fn/WaterPhase.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/RootFind.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::sim {
namespace {

// IAPWS SR1-86(1992), eqs. 1–3 and 6–7, plus Murphy & Koop (2005) Eq. 7 ice sublimation.
constexpr double TripleKelvin = 273.16;
constexpr double TriplePressurePa = 611.657;
constexpr double IceFusionHeatJkg = 333'550.0;
constexpr double CriticalDensityKgM3 = 322.0;
constexpr double NitrogenWeightPa = 0.78e5;
constexpr double WaterMolarMass = 18.015;
constexpr double CarbonMolarMass = 44.01;
constexpr double OxygenMolarMass = 31.998;
constexpr double NitrogenMolarMass = 28.014;

// Algebraic evaluation of IAPWS SR1-86(1992) rational-exponent power sums (eliminating
// 30+ transcendental pow calls per evaluation with exact sqrt/cbrt multiply chains).
// Vapor pressure exponents: {1, 1.5, 3, 3.5, 4, 7.5}.
inline double vaporPressureSum(double tau) {
    const double s = std::sqrt(tau);
    const double t2 = tau * tau;
    const double t3 = t2 * tau;
    const double t35 = t3 * s;
    const double t4 = t2 * t2;
    return -7.85951783 * tau
         +  1.84408259 * (tau * s)
         - 11.7866497  * t3
         + 22.6807411  * t35
         - 15.9618719  * t4
         +  1.80122502 * (t4 * t35);
}

// Derivative d/dtau of vaporPressureSum(tau): exponents {0, 0.5, 2, 2.5, 3, 6.5}.
inline double vaporPressureSlope(double tau) {
    const double s = std::sqrt(tau);
    const double t2 = tau * tau;
    const double t25 = t2 * s;
    const double t3 = t2 * tau;
    const double t4 = t2 * t2;
    return -7.85951783
         + (1.84408259 * 1.5) * s
         - (11.7866497 * 3.0) * t2
         + (22.6807411 * 3.5) * t25
         - (15.9618719 * 4.0) * t3
         + (1.80122502 * 7.5) * (t4 * t25);
}

// Liquid density exponents: {1/3, 2/3, 5/3, 16/3, 43/3, 110/3}.
inline double liquidDensitySum(double tau) {
    const double u1 = core::approx::cbrt(tau);
    const double u2 = u1 * u1;
    const double u4 = u2 * u2;
    const double u5 = u4 * u1;
    const double u8 = u4 * u4;
    const double u16 = u8 * u8;
    const double u32 = u16 * u16;
    const double u43 = u32 * u8 * u2 * u1;
    const double u64 = u32 * u32;
    const double u110 = u64 * u32 * u8 * u5 * u1;
    return  1.99274064 * u1
         +  1.09965342 * u2
         -  0.510839303 * u5
         -  1.75493479 * u16
         - 45.5170352 * u43
         - 6.74694450e5 * u110;
}

// Vapor density exponents: {2/6, 4/6, 8/6, 18/6, 37/6, 71/6}.
inline double vaporDensitySum(double tau) {
    const double v1 = std::sqrt(core::approx::cbrt(tau)); // tau^(1/6)
    const double v2 = v1 * v1;
    const double v4 = v2 * v2;
    const double v8 = v4 * v4;
    const double v16 = v8 * v8;
    const double v18 = v16 * v2;
    const double v32 = v16 * v16;
    const double v37 = v32 * v4 * v1;
    const double v71 = v37 * v32 * v2;
    return  -2.03150240 * v2
         -   2.68302940 * v4
         -   5.38626492 * v8
         -  17.2991605  * v18
         -  44.7586581  * v37
         -  63.9201063  * v71;
}

double saturatedPressure(double kelvin) {
    const double t = std::max(50.0, kelvin);
    if (t < TripleKelvin) {
        // Murphy & Koop (2005), Eq. 7: hexagonal ice sublimation vapor pressure (Pa),
        // joining IAPWS Wagner-Pruss continuously at 273.16 K (611.657 Pa).
        return core::approx::exp(9.550426 - 5723.265 / t + 3.53068 * core::approx::log(t) - 0.00728332 * t);
    }
    if (t >= WaterCriticalKelvin) {
        // Supercritical continuation along critical-point Clausius-Clapeyron slope.
        return WaterCriticalPressurePa * core::approx::exp(7.85951783 * (1.0 - WaterCriticalKelvin / t));
    }
    const double reduced = t / WaterCriticalKelvin;
    return WaterCriticalPressurePa * core::approx::exp(vaporPressureSum(1.0 - reduced) / reduced);
}

double dryWeight(DryGasColumn dry) {
    return NitrogenWeightPa + dry.carbonWeightPa + dry.oxygenWeightPa;
}

double dryMolesScaledToWater(DryGasColumn dry) {
    return WaterMolarMass * (NitrogenWeightPa / NitrogenMolarMass
                            + dry.carbonWeightPa / CarbonMolarMass
                            + dry.oxygenWeightPa / OxygenMolarMass);
}

// Invert p_v = p_total x_v for the mass of a well-mixed vapor column.
// Bower et al. (2022), Eq. C1; the sum of column weights gives total pressure.
double vaporMassAt(DryGasColumn dry, double vaporPa) {
    const double b = dryWeight(dry) - vaporPa;
    const double c = vaporPa * dryMolesScaledToWater(dry);
    const double discriminant = std::sqrt(b * b + 4.0 * c);
    const double weight = b >= 0.0 ? 2.0 * c / (b + discriminant) : (discriminant - b) / 2.0;
    return weight / physics::Gravity;
}

} // namespace

GasPressures gasPressures(DryGasColumn dry, double vaporKgM2) {
    const double vaporWeight = vaporKgM2 * physics::Gravity;
    const double total = dryWeight(dry) + vaporWeight;
    const double denom = dryMolesScaledToWater(dry) + vaporWeight;
    const double ratio = denom > 0.0 ? total / denom : 1.0;
    return {total, vaporWeight * ratio, dry.carbonWeightPa * (WaterMolarMass / CarbonMolarMass) * ratio, ratio};
}

double saturatedWaterPressurePa(double kelvin) {
    return saturatedPressure(kelvin);
}

double saturatedLiquidWaterDensity(double kelvin) {
    const double tau = 1.0 - std::clamp(kelvin, TripleKelvin, WaterCriticalKelvin) / WaterCriticalKelvin;
    return CriticalDensityKgM3 * (1.0 + liquidDensitySum(tau));
}

double waterVaporisationHeat(double kelvin) {
    if (kelvin < TripleKelvin) {
        // Ice sublimation latent heat (~2.834 MJ/kg at 273.16 K, constant within ~0.2% over 150-273 K;
        // Murphy & Koop 2005, §2).
        return waterVaporisationHeat(TripleKelvin) + IceFusionHeatJkg;
    }
    const double reduced = std::min(kelvin, WaterCriticalKelvin) / WaterCriticalKelvin;
    const double tau = 1.0 - reduced;
    if (tau <= 0.0) return 0.0;
    const double vpSum = vaporPressureSum(tau);
    const double slope = vaporPressureSlope(tau);
    // Clapeyron: h_v - h_l = T (1/rho_v - 1/rho_l) dp_sat/dT.
    const double pressure = WaterCriticalPressurePa * core::approx::exp(vpSum / reduced);
    const double liquidDensity = CriticalDensityKgM3 * (1.0 + liquidDensitySum(tau));
    const double vaporDensity = CriticalDensityKgM3 * core::approx::exp(vaporDensitySum(tau));
    return -pressure * (slope + vpSum / reduced)
                     * (1.0 / vaporDensity - 1.0 / liquidDensity);
}

WaterPartition partitionWater(DryGasColumn dry, double kelvin, double availableKgM2, double dissolvedPerRootPa) {
    if (availableKgM2 <= 0.0) return {};
    double maxVapor = availableKgM2;
    if (kelvin < WaterCriticalKelvin) {
        const double saturation = saturatedPressure(kelvin);
        const double vapor = vaporMassAt(dry, saturation);
        const double dissolved = dissolvedPerRootPa * std::sqrt(saturation);
        if (vapor + dissolved < availableKgM2)
            return {vapor, dissolved, availableKgM2 - vapor - dissolved};
        maxVapor = std::min(maxVapor, vapor);
    }
    if (dissolvedPerRootPa <= 0.0) return {availableKgM2, 0.0, 0.0};

    // Unsaturated equilibrium is monotone in the mass of the vapor column.
    const double weight = dryWeight(dry);
    const double moles = dryMolesScaledToWater(dry);
    const auto residual = [&](double vapor) {
        const double q = vapor * physics::Gravity;
        const double partial = q * (weight + q) / (moles + q);
        return availableKgM2 - (vapor + dissolvedPerRootPa * std::sqrt(partial));
    };
    const double vapor = core::illinoisRoot(0.0, maxVapor, availableKgM2, residual(maxVapor),
                                      residual, 48, std::max(1.0e-13 * maxVapor, 1.0e-15));
    return {vapor, availableKgM2 - vapor, 0.0};
}

MagmaVolatilePartition partitionMagmaVolatiles(double oxygenWeightPa, double kelvin,
                                              double waterKgM2, double waterPerRootPa,
                                              double carbonKgM2, double carbonPerPa) {
    waterKgM2 = std::max(0.0, waterKgM2);
    waterPerRootPa = std::max(0.0, waterPerRootPa);
    carbonKgM2 = std::max(0.0, carbonKgM2);
    if (carbonKgM2 <= 0.0 || carbonPerPa <= 0.0)
        return {partitionWater({carbonKgM2 * physics::Gravity, oxygenWeightPa}, kelvin, waterKgM2, waterPerRootPa),
                carbonKgM2, 0.0};

    const DryGasColumn background{0.0, oxygenWeightPa};
    const double dryMass = dryWeight(background) / physics::Gravity;
    const double dryEquivalentMoles = dryMolesScaledToWater(background) / physics::Gravity;
    constexpr double CarbonMolarRatio = WaterMolarMass / CarbonMolarMass;
    const bool subcritical = kelvin < WaterCriticalKelvin;
    const double saturation = subcritical ? saturatedPressure(kelvin) : 0.0;
    const double saturatedDissolved = waterPerRootPa * std::sqrt(saturation);
    const auto partitionAt = [&](double ratio) {
        const double pressurePerMass = physics::Gravity * ratio;
        const double carbon = carbonKgM2 / (1.0 + carbonPerPa * pressurePerMass * CarbonMolarRatio);
        const double saturatedVapor = saturation / pressurePerMass;
        WaterPartition water{waterKgM2, 0.0, 0.0};
        if (subcritical && saturatedVapor + saturatedDissolved < waterKgM2) {
            water = {saturatedVapor, saturatedDissolved, waterKgM2 - saturatedVapor - saturatedDissolved};
        } else if (waterKgM2 > 0.0 && waterPerRootPa > 0.0) {
            // For unsaturated steam, m + capacity*sqrt(p_v) is the
            // available mass and p_v = g*m*ratio.
            const double a = waterPerRootPa * std::sqrt(pressurePerMass);
            const double root = (2.0 * waterKgM2) / (a + std::sqrt(a * a + 4.0 * waterKgM2));
            water.vaporKgM2 = std::min(waterKgM2, root * root);
            water.dissolvedKgM2 = waterKgM2 - water.vaporKgM2;
        }
        return MagmaVolatilePartition{water, carbon, carbonKgM2 - carbon};
    };

    // Bower et al. (2019), Appendix A, and MagmOc 2.0, Eqs. 1–3.
    // The common pressure ratio is the mean molar mass over the water
    // molar mass. Each gas column decreases at most as 1/ratio, so the
    // total weight minus ratio times the scaled moles decreases strictly.
    constexpr double Lo = 1.0;
    constexpr double Hi = 1.0 / CarbonMolarRatio;
    const auto residual = [&](double ratio) {
        const auto phase = partitionAt(ratio);
        const double vapor = phase.water.vaporKgM2;
        const double carbon = phase.carbonGasKgM2;
        const double totalMass = dryMass + vapor + carbon;
        const double equivalentMoles = dryEquivalentMoles + vapor + carbon * CarbonMolarRatio;
        return totalMass - ratio * equivalentMoles;
    };
    const double ratio = core::illinoisRoot(Lo, Hi, residual(Lo), residual(Hi), residual, 48, 1.0e-13);
    return partitionAt(ratio);
}

namespace {

constexpr int PsatBins = 512;
constexpr double PsatBinWidthK = (WaterCriticalKelvin - TripleKelvin) / double(PsatBins);
struct PsatKnot {
    double p, dp; // P_sat (Pa) and dP_sat/dbin (Pa/bin)
};

const std::array<PsatKnot, PsatBins + 1>& psatTable() {
    static const auto table = [] {
        std::array<PsatKnot, PsatBins + 1> t{};
        for (int i = 0; i <= PsatBins; ++i) {
            const double k = std::lerp(TripleKelvin, WaterCriticalKelvin, double(i) / double(PsatBins));
            const double r = k / WaterCriticalKelvin;
            const double tau = std::max(0.0, 1.0 - r);
            const double s = vaporPressureSum(tau);
            const double p = WaterCriticalPressurePa * core::approx::exp(s / r);
            const double ds = vaporPressureSlope(tau);
            const double dpdk = -p * (ds + s / r) / k;
            t[size_t(i)] = {p, dpdk * PsatBinWidthK};
        }
        return t;
    }();
    return table;
}

} // namespace

WaterPhase waterPhaseAt(double kelvin, double waterInventoryPa) {
    if (kelvin >= WaterCriticalKelvin || waterInventoryPa <= 0.0) return {0.0, waterInventoryPa};
    double satPa;
    if (kelvin >= TripleKelvin) {
        const auto& table = psatTable();
        const double pos = (kelvin - TripleKelvin) * (1.0 / PsatBinWidthK);
        const size_t i = std::min(size_t(pos), size_t(PsatBins - 1));
        const double u = pos - double(i);
        const double u2 = u * u;
        const double u3 = u2 * u;
        const auto& a = table[i];
        const auto& b = table[i + 1];
        // Cubic Hermite interpolation matches IAPWS Wagner-Pruss to < 1e-8 relative in the
        // temperate range (< 3.2e-6 near T_crit at 646.8 K).
        satPa = (2.0 * u3 - 3.0 * u2 + 1.0) * a.p + (u3 - 2.0 * u2 + u) * a.dp
              + (-2.0 * u3 + 3.0 * u2) * b.p + (u3 - u2) * b.dp;
    } else {
        satPa = saturatedPressure(kelvin);
    }
    const double vaporPa = std::min(waterInventoryPa, satPa);
    return {1.0 - vaporPa / waterInventoryPa, vaporPa};
}

double boilingPointK(double totalPressurePa) {
    if (totalPressurePa <= 0.0) return 50.0;
    if (totalPressurePa >= WaterCriticalPressurePa) return WaterCriticalKelvin;
    if (totalPressurePa < TriplePressurePa) {
        const double logTarget = core::approx::log(totalPressurePa);
        const auto logResidual = [&](double k) { return logTarget - core::approx::log(saturatedPressure(k)); };
        return core::illinoisRoot(50.0, TripleKelvin, logResidual(50.0), logTarget - core::approx::log(TriplePressurePa),
                            logResidual, 48, 1.0e-9);
    }
    // Binary search the 513-knot saturation table (9 comparisons -> 0.73 K bracket),
    // then polish via safeguarded Illinois root finder in ~3-4 evaluations.
    const auto& table = psatTable();
    size_t loIdx = 0, hiIdx = size_t(PsatBins);
    while (loIdx + 1 < hiIdx) {
        const size_t midIdx = (loIdx + hiIdx) >> 1;
        if (table[midIdx].p <= totalPressurePa) loIdx = midIdx;
        else hiIdx = midIdx;
    }
    const double lo = std::lerp(TripleKelvin, WaterCriticalKelvin, double(loIdx) / double(PsatBins));
    const double hi = std::lerp(TripleKelvin, WaterCriticalKelvin, double(hiIdx) / double(PsatBins));
    return core::illinoisRoot(lo, hi, totalPressurePa - table[loIdx].p, totalPressurePa - table[hiIdx].p,
                        [&](double k) { return totalPressurePa - saturatedPressure(k); }, 32, 1.0e-9);
}

} // namespace derivean::sim
