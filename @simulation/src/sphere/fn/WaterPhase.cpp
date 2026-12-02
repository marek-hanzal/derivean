// Water saturation curve, boiling point, dry/moist enthalpy and atmosphere-ocean
// phase partitioning share one thermodynamic owner (312 lines).
#include "sphere/fn/WaterPhase.hpp"

#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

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

struct SaturationTerm {
    double coefficient;
    double exponent;
};

constexpr std::array VaporPressureTerms{
    SaturationTerm{-7.85951783, 1.0},
    SaturationTerm{1.84408259, 1.5},
    SaturationTerm{-11.7866497, 3.0},
    SaturationTerm{22.6807411, 3.5},
    SaturationTerm{-15.9618719, 4.0},
    SaturationTerm{1.80122502, 7.5},
};

constexpr std::array LiquidDensityTerms{
    SaturationTerm{1.99274064, 1.0 / 3.0},
    SaturationTerm{1.09965342, 2.0 / 3.0},
    SaturationTerm{-0.510839303, 5.0 / 3.0},
    SaturationTerm{-1.75493479, 16.0 / 3.0},
    SaturationTerm{-45.5170352, 43.0 / 3.0},
    SaturationTerm{-6.74694450e5, 110.0 / 3.0},
};

constexpr std::array VaporDensityTerms{
    SaturationTerm{-2.03150240, 2.0 / 6.0},
    SaturationTerm{-2.68302940, 4.0 / 6.0},
    SaturationTerm{-5.38626492, 8.0 / 6.0},
    SaturationTerm{-17.2991605, 18.0 / 6.0},
    SaturationTerm{-44.7586581, 37.0 / 6.0},
    SaturationTerm{-63.9201063, 71.0 / 6.0},
};

double powerSum(const std::array<SaturationTerm, 6>& terms, double tau) {
    double sum = 0.0;
    for (const auto [coefficient, exponent] : terms) sum += coefficient * exact::pow(tau, exponent);
    return sum;
}

double saturatedPressure(double kelvin) {
    const double t = std::max(50.0, kelvin);
    if (t < TripleKelvin) {
        // Murphy & Koop (2005), Eq. 7: hexagonal ice sublimation vapor pressure (Pa),
        // joining IAPWS Wagner-Pruss continuously at 273.16 K (611.657 Pa).
        return exact::exp(9.550426 - 5723.265 / t + 3.53068 * exact::log(t) - 0.00728332 * t);
    }
    if (t >= WaterCriticalKelvin) {
        // Supercritical continuation along critical-point Clausius-Clapeyron slope.
        return WaterCriticalPressurePa * exact::exp(7.85951783 * (1.0 - WaterCriticalKelvin / t));
    }
    const double reduced = t / WaterCriticalKelvin;
    return WaterCriticalPressurePa * exact::exp(powerSum(VaporPressureTerms, 1.0 - reduced) / reduced);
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
    return weight / Gravity;
}

} // namespace

GasPressures gasPressures(DryGasColumn dry, double vaporKgM2) {
    const double vaporWeight = vaporKgM2 * Gravity;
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
    return CriticalDensityKgM3 * (1.0 + powerSum(LiquidDensityTerms, tau));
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
    double slope = 0.0;
    for (const auto [coefficient, exponent] : VaporPressureTerms)
        slope += coefficient * exponent * exact::pow(tau, exponent - 1.0);
    // Clapeyron: h_v - h_l = T (1/rho_v - 1/rho_l) dp_sat/dT.
    const double pressure = saturatedPressure(kelvin);
    const double liquidDensity = saturatedLiquidWaterDensity(kelvin);
    const double vaporDensity = CriticalDensityKgM3 * exact::exp(powerSum(VaporDensityTerms, tau));
    return -pressure * (slope + powerSum(VaporPressureTerms, tau) / reduced)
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
    double lo = 0.0, hi = maxVapor;
    for (int i = 0; i < 36; ++i) {
        const double vapor = std::midpoint(lo, hi);
        const double q = vapor * Gravity;
        const double partial = q * (weight + q) / (moles + q);
        if (vapor + dissolvedPerRootPa * std::sqrt(partial) < availableKgM2) lo = vapor;
        else hi = vapor;
    }
    const double vapor = std::midpoint(lo, hi);
    return {vapor, availableKgM2 - vapor, 0.0};
}

MagmaVolatilePartition partitionMagmaVolatiles(double oxygenWeightPa, double kelvin,
                                              double waterKgM2, double waterPerRootPa,
                                              double carbonKgM2, double carbonPerPa) {
    waterKgM2 = std::max(0.0, waterKgM2);
    waterPerRootPa = std::max(0.0, waterPerRootPa);
    carbonKgM2 = std::max(0.0, carbonKgM2);
    if (carbonKgM2 <= 0.0 || carbonPerPa <= 0.0)
        return {partitionWater({carbonKgM2 * Gravity, oxygenWeightPa}, kelvin, waterKgM2, waterPerRootPa),
                carbonKgM2, 0.0};

    const DryGasColumn background{0.0, oxygenWeightPa};
    const double dryMass = dryWeight(background) / Gravity;
    const double dryEquivalentMoles = dryMolesScaledToWater(background) / Gravity;
    constexpr double CarbonMolarRatio = WaterMolarMass / CarbonMolarMass;
    const bool subcritical = kelvin < WaterCriticalKelvin;
    const double saturation = subcritical ? saturatedPressure(kelvin) : 0.0;
    const double saturatedDissolved = waterPerRootPa * std::sqrt(saturation);
    const auto partitionAt = [&](double ratio) {
        const double pressurePerMass = Gravity * ratio;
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
    double lo = 1.0, hi = 1.0 / CarbonMolarRatio;
    for (int i = 0; i < 40; ++i) {
        const double ratio = std::midpoint(lo, hi);
        const auto phase = partitionAt(ratio);
        const double vapor = phase.water.vaporKgM2;
        const double carbon = phase.carbonGasKgM2;
        const double totalMass = dryMass + vapor + carbon;
        const double equivalentMoles = dryEquivalentMoles + vapor + carbon * CarbonMolarRatio;
        if (totalMass > ratio * equivalentMoles) lo = ratio;
        else hi = ratio;
    }
    return partitionAt(std::midpoint(lo, hi));
}

WaterEnergyCurve waterEnergyCurve(DryGasColumn dry) {
    // The temperature-dependent IAPWS terms are common to all planets and steps.
    // Only the conversion from partial pressure to column mass depends on the dry gases.
    static const auto saturation = [] {
        std::array<std::array<double, 2>, 65> samples;
        for (size_t i = 0; i < samples.size(); ++i) {
            const double t = std::lerp(TripleKelvin, WaterCriticalKelvin, double(i) / double(samples.size() - 1));
            samples[i] = {saturatedPressure(t), waterVaporisationHeat(t)};
        }
        return samples;
    }();

    WaterEnergyCurve curve{};
    double previousLatent = saturation.front()[1];
    for (size_t i = 0; i < saturation.size(); ++i) {
        const auto [pressure, latent] = saturation[i];
        const double vapor = vaporMassAt(dry, pressure);
        curve.vaporKgM2[i + 1] = vapor;
        curve.latentJm2[i + 1] = curve.latentJm2[i]
            + (vapor - curve.vaporKgM2[i]) * std::midpoint(previousLatent, latent);
        previousLatent = latent;
    }
    return curve;
}

double waterLatentJm2(const WaterEnergyCurve& curve, double vaporKgM2) {
    const auto above = std::upper_bound(curve.vaporKgM2.begin(), curve.vaporKgM2.end(), vaporKgM2);
    if (above == curve.vaporKgM2.begin()) return 0.0;
    if (above == curve.vaporKgM2.end()) return curve.latentJm2.back();
    const size_t i = size_t(above - curve.vaporKgM2.begin());
    const double fraction = (vaporKgM2 - curve.vaporKgM2[i - 1]) / (curve.vaporKgM2[i] - curve.vaporKgM2[i - 1]);
    return std::lerp(curve.latentJm2[i - 1], curve.latentJm2[i], fraction);
}

WaterPhase waterPhaseAt(double kelvin, double waterInventoryPa) {
    if (kelvin >= WaterCriticalKelvin || waterInventoryPa <= 0.0) return {0.0, waterInventoryPa};
    constexpr int Bins = 512;
    constexpr double BinWidthK = (WaterCriticalKelvin - TripleKelvin) / double(Bins);
    struct PsatKnot {
        double p, dp; // P_sat (Pa) and dP_sat/dbin (Pa/bin)
    };
    static const auto psatTable = [] {
        std::array<PsatKnot, Bins + 1> t{};
        for (int i = 0; i <= Bins; ++i) {
            const double k = std::lerp(TripleKelvin, WaterCriticalKelvin, double(i) / double(Bins));
            const double r = k / WaterCriticalKelvin;
            const double tau = std::max(0.0, 1.0 - r);
            const double s = powerSum(VaporPressureTerms, tau);
            const double p = WaterCriticalPressurePa * exact::exp(s / r);
            double ds = VaporPressureTerms[0].coefficient; // exponent 1.0 -> tau^0 = 1
            if (tau > 0.0) {
                for (size_t j = 1; j < VaporPressureTerms.size(); ++j)
                    ds += VaporPressureTerms[j].coefficient * VaporPressureTerms[j].exponent
                        * exact::pow(tau, VaporPressureTerms[j].exponent - 1.0);
            }
            const double dpdk = -p * (ds + s / r) / k;
            t[size_t(i)] = {p, dpdk * BinWidthK};
        }
        return t;
    }();
    double satPa;
    if (kelvin >= TripleKelvin) {
        const double pos = (kelvin - TripleKelvin) * (1.0 / BinWidthK);
        const size_t i = std::min(size_t(pos), size_t(Bins - 1));
        const double u = pos - double(i);
        const double u2 = u * u;
        const double u3 = u2 * u;
        const auto& a = psatTable[i];
        const auto& b = psatTable[i + 1];
        // Cubic Hermite interpolation matches IAPWS Wagner-Pruss to < 1e-8 relative (~1e-4 Pa at 373 K).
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
    double lo = totalPressurePa < TriplePressurePa ? 50.0 : TripleKelvin;
    double hi = totalPressurePa < TriplePressurePa ? TripleKelvin : WaterCriticalKelvin;
    for (int i = 0; i < 32; ++i) {
        const double mid = std::midpoint(lo, hi);
        if (saturatedPressure(mid) <= totalPressurePa) lo = mid;
        else hi = mid;
    }
    return lo;
}

} // namespace derivean::sim
