// Depth-averaged plastic strain/work response and Bercovici & Ricard (2014) grain-size damage kinetics.
#include "petrology/constant/Silicate.hpp"
#include "rheology/fn/LidStrengthInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "physics/constant/Codata.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::rheology {

LidPlasticResponse lidPlasticResponse(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                                      double strainPerSecond, double extensionShare,
                                      double fabricYieldScale) {
    if (!meta.valid || !(strainPerSecond > 0.0)) return {};
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double cap = double(meta.localMaxViscosity);
    const double sigmaCap = 2.0 * cap * rate;
    const double anderson = effectiveExtensionRatio(meta, extensionShare);
    const double gougeStrike = andersonStrikeSlipRatioFor(petrology::MinFaultFriction);
    const double gougeExt = andersonExtensionRatioFor(petrology::MinFaultFriction);
    const double extClamped = std::clamp(extensionShare, 0.0, 1.0);
    const double gougeAnderson = extClamped <= 0.5
        ? flerp(1.0, gougeStrike, 2.0 * extClamped)
        : flerp(gougeStrike, gougeExt, 2.0 * (extClamped - 0.5));
    const double intactBlend = double(meta.intactBlend);
    const double fabricScale = std::clamp(fabricYieldScale, 0.0, 1.0);
    const bool damaged = decodeMetaDamaged(meta.valid);
    // Bit-identical cap fast-path on intact rock: conservative lower bound across all 8 layers.
    if (!damaged && double(meta.minYield) * std::min(anderson, gougeAnderson) * fabricScale >= sigmaCap) return {};
    double strainSum = 0.0;
    double workSum = 0.0;
    for (int layer = 0; layer < 8; ++layer) {
        const double gougeY = double(layers.yieldGouge[size_t(layer)]) * gougeAnderson;
        const double baseY = flerp(gougeY, double(layers.yieldIntact[size_t(layer)]) * anderson, intactBlend);
        const double coulombY = fabricScale < 1.0 ? std::max(gougeY, baseY * fabricScale) : baseY;
        const double yield = std::min(coulombY, double(layers.yieldPeierls[size_t(layer)]));
        if (!damaged && yield >= sigmaCap) continue;
        // Exact shared-stress yield check: effStress < sigma_ductile*(rate) iff
        // evalDuctileCreepRates(effStress).total() < rate (matches lidViscosityForStrain exactly).
        const double effStress = damaged ? std::min(yield, sigmaCap) : yield;
        const double atDuctile = evalDuctileCreepRates(
            effStress,
            double(layers.etaDiff[size_t(layer)]),
            double(layers.etaDisl[size_t(layer)]),
            double(layers.etaQuartz[size_t(layer)])).total();
        if (atDuctile < rate) {
            const double atCap = (!damaged && cap > 0.0) ? (yield / (2.0 * cap)) : 0.0;
            const double excessRate = std::max(0.0, strainPerSecond - std::max(atCap, atDuctile));
            strainSum += excessRate;
            // Continuum dissipation rate Psi = tau_ij * eps_ij^p = 2 * tau_II * eps_II^p (Ranalli 1995; Gerya 2010).
            workSum += 2.0 * effStress * excessRate;
        }
    }
    return {strainSum * (1.0 / 8.0), workSum * (1.0 / 8.0)};
}

LidPlasticResponse lidPlasticResponse(const LidStrengthProfile& profile, double strainPerSecond,
                                      double extensionShare, double fabricYieldScale) {
    return lidPlasticResponse(profile.meta, profile.layers, strainPerSecond, extensionShare, fabricYieldScale);
}

LidDamageEvolution lidDamageEvolution(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                                      double strainPerSecond, double extensionShare,
                                      double surfaceKelvin, double baseKelvin, double currentDamage,
                                      double dtYears, double magmaShare, double fabricYieldScale) {
    const double old = std::clamp(currentDamage, 0.0, 1.0);
    const auto resp = lidPlasticResponse(meta, layers, strainPerSecond, extensionShare, fabricYieldScale);
    const double baseExt = std::max(0.15, decodeAndersonExt(meta.valid));
    const double extRatio = effectiveExtensionRatio(meta, extensionShare);
    const double magmaWorkScale = std::min(1.0, extRatio / baseExt);
    // Exact Bercovici & Ricard (2014) / Austin & Evans (2007) Eqs. 3-4 nonlinear grain-size ODE:
    //   dD/dt = r_d0 * exp(-L*D) - r_h0 * exp(4*L*D),  L = ln(d_0 / d_min), x = d / d_0 = exp(-L*D).
    //   Steady-state paleowattmeter equilibrium: d_eq / d_0 = (r_h0 / r_d0)^(1/5) => D_eq = ln(r_d0/r_h0)/(5 L).
    const double spanL = logGrainSpan();
    const double workScaleJm3 = (GrainSurfaceFactor * GrainBoundaryEnergyJm2 * spanL)
        / (DamageWorkPartitionF * IntactGrainDiamM);
    const double rHeal0 = lidDamageRecoveryPerYear(surfaceKelvin, baseKelvin);
    const double rDmg0 = (resp.plasticWorkWm3 * astronomy::JulianYear / (workScaleJm3 * magmaWorkScale))
        * std::clamp(1.0 - magmaShare, 0.0, 1.0);
    const double xMin = MyloniteGrainDiamM / IntactGrainDiamM;
    const double x0 = core::exact::exp(-spanL * old);
    const double x0Pow4 = (x0 * x0) * (x0 * x0);
    const double instDmg = rDmg0 * x0;
    const double instHeal = rHeal0 / x0Pow4;
    if (old == 0.0 && rDmg0 <= rHeal0)
        return {resp.plasticStrainPerSecond, resp.plasticWorkWm3, instDmg, instHeal, 0.0, 0.0};
    const double equilibrium = (rDmg0 > rHeal0)
        ? (rHeal0 > 0.0 ? std::clamp(core::exact::log(rDmg0 / rHeal0) / (5.0 * spanL), 0.0, 1.0) : 1.0)
        : 0.0;
    double x = x0;
    if (dtYears > 0.0) {
        if (!(rDmg0 > 0.0)) {
            // Exact analytical Zener-pinned grain growth: x(t) = (x0^4 + 4 L r_h0 dt)^(1/4).
            x = std::min(1.0, std::sqrt(std::sqrt(x0Pow4 + 4.0 * spanL * rHeal0 * dtYears)));
        } else if (!(rHeal0 > 0.0)) {
            // Exact analytical grain-size reduction: 1/x - 1/x0 = L r_d0 dt.
            x = std::max(xMin, x0 / (1.0 + x0 * spanL * rDmg0 * dtYears));
        } else {
            // Safeguarded implicit substeps in y = x^4 on dy/dt = 4*L*(r_h0 - r_d0*y^(5/4)):
            // smooth and strictly convex (g'(y) = 1 + 5*h*r_d0*y^(1/4) >= 1) with exact analytical
            // recovery of Zener healing (x0^4 + 4*L*r_h0*dt)^(1/4) as r_d0 -> 0+.
            const double xEq = core::exact::exp(-spanL * equilibrium);
            const double yEq = (xEq * xEq) * (xEq * xEq);
            const double yLo = std::min(x0Pow4, yEq), yHi = std::max(x0Pow4, yEq);
            double y = x0Pow4;
            constexpr int Steps = 8;
            const double h = (spanL * dtYears) / double(Steps);
            for (int s = 0; s < Steps; ++s) {
                const double yPrev = y;
                const double xPrev = std::sqrt(std::sqrt(yPrev));
                const double xPred = yEq > yPrev
                    ? std::sqrt(std::sqrt(yPrev + 4.0 * h * rHeal0))
                    : xPrev / (1.0 + xPrev * h * rDmg0);
                y = std::clamp((xPred * xPred) * (xPred * xPred), yLo, yHi);
                for (int it = 0; it < 5; ++it) {
                    const double xr = std::sqrt(std::sqrt(y));
                    const double f = y - yPrev - 4.0 * h * (rHeal0 - rDmg0 * y * xr);
                    const double df = 1.0 + 5.0 * h * rDmg0 * xr;
                    const double delta = f / df;
                    y = std::clamp(y - delta, yLo, yHi);
                    if (std::abs(delta) <= 1.0e-14 * (y + 1.0e-30)) break;
                }
            }
            x = std::sqrt(std::sqrt(y));
        }
    }
    const double next = std::clamp(-core::exact::log(std::clamp(x, xMin, 1.0)) / spanL, 0.0, 1.0);
    return {resp.plasticStrainPerSecond, resp.plasticWorkWm3, instDmg, instHeal, equilibrium, next};
}

LidDamageEvolution lidDamageEvolution(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare,
                                      double surfaceKelvin, double baseKelvin, double currentDamage,
                                      double dtYears, double magmaShare, double fabricYieldScale) {
    return lidDamageEvolution(profile.meta, profile.layers, strainPerSecond, extensionShare,
                              surfaceKelvin, baseKelvin, currentDamage, dtYears, magmaShare, fabricYieldScale);
}

LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond,
                                  double cratonShare, double damage, double baseKelvin,
                                  double felsicM, double minMaxViscosity, double extensionShare,
                                  double inheritedFaultYieldShare, double plumeAnomalyK) {
    const auto profile = prepareLidStrengthProfile(surfaceKelvin, thicknessM, friction, cratonShare, damage,
                                                   baseKelvin, felsicM, minMaxViscosity, inheritedFaultYieldShare, plumeAnomalyK);
    if (!profile.meta.valid) return {};
    return {lidViscosityForStrain(profile, strainPerSecond, extensionShare),
            lidPlasticResponse(profile, strainPerSecond, extensionShare).plasticStrainPerSecond};
}

double lidDamageRecoveryPerYear(double surfaceKelvin, double baseKelvin) {
    // Bercovici & Ricard (2014) Methods; Hiraga et al. (2010): Zener-pinned two-phase olivine-pyroxene
    // grain growth d(R^q)/dt = G_I0 * exp(-E_g / (R_gas * T_core)), q = 4, E_g = 300 kJ/mol,
    // G_I0 = 3e-9 m^4/s in grain radius R = d/2 (R_0 = 0.5 mm), evaluated at the olivine brittle-ductile
    // transition core (~839 K = 566 C on modern Earth; ~1083 K on Venus; Kohlstedt et al. 1995).
    constexpr double ActivationK = GrainGrowthActJ / physics::MolarGasConstant;
    constexpr double IntactGrainRadiusM = 0.5 * IntactGrainDiamM;
    constexpr double R0PowQ = IntactGrainRadiusM * IntactGrainRadiusM * IntactGrainRadiusM * IntactGrainRadiusM;
    const double prefactorPerYear = (GrainGrowthG0M4S * astronomy::JulianYear)
        / (GrainGrowthExponent * R0PowQ * logGrainSpan());
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max({baseKelvin, surfaceKelvin, 150.0}));
    const double coreK = std::max(150.0, flerp(std::max(surfaceKelvin, 0.0), lidBaseK, 0.455));
    return prefactorPerYear * core::approx::exp(-ActivationK / coreK);
}

} // namespace derivean::rheology
