// Depth-averaged plastic strain/work response and Bercovici & Ricard (2014) grain-size damage kinetics.
#include "petrology/constant/Silicate.hpp"
#include "rheology/fn/LidStrengthInternal.hpp"

#include "astronomy/constant/Sky.hpp"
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
    // Exact Bercovici & Ricard (2014) / Austin & Evans (2007) Eq. 3 grain-size damage kinetics:
    //   d_dot_red = -f * Psi * d^2 / (pi * gamma) with Psi = 2 * tau_II * eps_II^p.
    //   In log-grain-size damage D = ln(d_0 / d) / ln(d_0 / d_min), the characteristic
    //   volumetric energy is W_0 = pi * gamma * ln(d_0 / d_min) / (f * d_0).
    const double workScaleJm3 = (GrainSurfaceFactor * GrainBoundaryEnergyJm2 * logGrainSpan())
        / (DamageWorkPartitionF * IntactGrainDiamM);
    const double recoveryRate = lidDamageRecoveryPerYear(surfaceKelvin, baseKelvin);
    const double workFloorWm3 = (recoveryRate / astronomy::JulianYear) * workScaleJm3 * magmaWorkScale * (1.0 - old);
    const double netWorkWm3 = std::max(0.0, resp.plasticWorkWm3 - workFloorWm3);
    if (old == 0.0 && netWorkWm3 == 0.0)
        return {resp.plasticStrainPerSecond, resp.plasticWorkWm3, 0.0, 0.0, 0.0, 0.0};
    const double damageRate = (netWorkWm3 * astronomy::JulianYear / (workScaleJm3 * magmaWorkScale))
        * std::clamp(1.0 - magmaShare, 0.0, 1.0);
    const double totalRate = damageRate + recoveryRate;
    const double equilibrium = totalRate > 0.0 ? damageRate / totalRate : 0.0;
    const double next = dtYears > 0.0
        ? equilibrium + (old - equilibrium) * core::approx::exp(-totalRate * dtYears)
        : old;
    return {resp.plasticStrainPerSecond, resp.plasticWorkWm3, damageRate, recoveryRate, equilibrium, next};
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
    // grain growth d(R^q)/dt = G_I0 * exp(-E_g / (R_gas * T_mid)), q = 4, E_g = 300 kJ/mol,
    // G_I0 = 3e-9 m^4/s, giving log-grain-size healing rate G_I / (q * d_0^q * ln(d_0 / d_min)).
    constexpr double ActivationK = GrainGrowthActJ / physics::MolarGasConstant;
    constexpr double D0PowQ = IntactGrainDiamM * IntactGrainDiamM * IntactGrainDiamM * IntactGrainDiamM;
    const double prefactorPerYear = (GrainGrowthG0M4S * astronomy::JulianYear)
        / (GrainGrowthExponent * D0PowQ * logGrainSpan());
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max({baseKelvin, surfaceKelvin, 150.0}));
    const double midpointK = std::max(150.0, 0.5 * (std::max(surfaceKelvin, 0.0) + lidBaseK));
    return prefactorPerYear * core::approx::exp(-ActivationK / midpointK);
}

} // namespace derivean::rheology
