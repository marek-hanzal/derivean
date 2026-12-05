// Depth-profile preparation (Byerlee friction, Buck magma-dike tension, Hirth & Kohlstedt pressure
// activation) and hot-path rigid-cap / shared-stress viscosity evaluation.
#include "petrology/constant/Silicate.hpp"
#include "rheology/fn/LidStrengthInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/type/LidMomentumTypes.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::rheology {

double grainDamageSoftening(double logDamage) {
    const double dmg = std::clamp(logDamage, 0.0, 1.0);
    if (!(dmg > 0.0)) return 0.0;
    constexpr double InvMaxGrainLoss = 1.0 / (1.0 - MyloniteGrainDiamM / IntactGrainDiamM);
    return std::clamp((-core::approx::expm1(-logGrainSpan() * dmg)) * InvMaxGrainLoss, 0.0, 1.0);
}

void prepareLidStrengthProfileInto(double surfaceKelvin, double thicknessM, double friction,
                                   LidStrengthMeta& meta, LidStrengthLayers& layers,
                                   double cratonShare, double damage, double baseKelvin,
                                   double felsicM, double minMaxViscosity,
                                   double inheritedFaultYieldShare, double plumeAnomalyK) {
    if (thicknessM <= 0.0) {
        meta = {};
        return;
    }
    constexpr int Layers = 8;
    const double craton = std::clamp(cratonShare, 0.0, 1.0);
    const double dmg = std::clamp(damage, 0.0, 1.0);
    const double lidBaseK = std::min(petrology::PrimordialSolidusK, std::max({baseKelvin, surfaceKelvin, 150.0}));
    // Reuss (1929) series compliance cap between intact plate interior (MaximumLithosphereViscosity,
    // scaled on dehydrated cratons by the exact Hirth & Kohlstedt 2003 dry/wet olivine contrast)
    // and mature fault zone evaluated at ReferenceStrain (Gao & Wang 2014: 15 MPa / (2 * 1e-15 s^-1) = 7.5e21 Pa s).
    constexpr double FaultZoneCapPaS = MegathrustShearStressPa / (2.0 * ReferenceStrain);
    const double cratonDehydrationRatio = craton > 0.0
        ? (lidRootViscosity(craton) / lidRootViscosity(0.0))
        : 1.0;
    const double baseCap = std::max(MaximumViscosity, minMaxViscosity) * cratonDehydrationRatio;
    // Physical grain-size ratio x = d / d_0 = exp(-L * dmg) from Bercovici & Ricard (2014)
    // and Austin & Evans (2007): Coble diffusion creep scales as (d / d_0)^3 = x^3, while
    // fault-zone compliance and brittle gouge softening track fractional grain-size loss
    // w = (d_0 - d) / (d_0 - d_min) = (1 - x) / (1 - d_min / d_0) in [0, 1].
    const double grainRatio = dmg > 0.0 ? core::approx::exp(-logGrainSpan() * dmg) : 1.0;
    const double grainCubeScale = grainRatio * grainRatio * grainRatio;
    const double faultSoftening = grainDamageSoftening(dmg);
    const double localCap = 1.0 / ((1.0 - faultSoftening) / baseCap + faultSoftening / FaultZoneCapPaS);
    meta.localMaxViscosity = float(std::min(MaxProfileEta, localCap));

    // Unified brittle weakening from intact Byerlee (1978) strength down to physical fault-gouge
    // friction MinFaultFriction = 0.04 (Saffer & Tobin 2011; Gao & Wang 2014; Li & Gurnis 2024).
    const double effFriction = std::max(0.0, friction);
    const double poreFactor = effFriction / petrology::ByerleeHighFriction;
    const double frictionFloorShare = std::min(1.0, petrology::MinFaultFriction / std::max(petrology::MinFaultFriction, effFriction));
    const double brittleDamageWeakening = flerp(1.0, frictionFloorShare, faultSoftening);
    const double brittleKeep = std::min(brittleDamageWeakening,
                                        std::clamp(inheritedFaultYieldShare, frictionFloorShare, 1.0));
    const double intactBlend = frictionFloorShare < 1.0
        ? (brittleKeep - frictionFloorShare) / (1.0 - frictionFloorShare)
        : 1.0;
    const double crustDepth = std::max(0.0, felsicM);
    constexpr double CrustGradPaPerM = petrology::FelsicDensity * physics::Gravity;
    constexpr double LithoGradPaPerM = petrology::MantleDensity * physics::Gravity;
    constexpr double InvDislDenom = 1.0 / (StressExponent * physics::MolarGasConstant);
    constexpr double InvGasConst = 1.0 / physics::MolarGasConstant;
    const double localCapThreshold = 4.0 * double(meta.localMaxViscosity);
    float minEtaDisl = std::numeric_limits<float>::infinity();
    float minEtaDiff = std::numeric_limits<float>::infinity();
    float minEtaQuartz = std::numeric_limits<float>::infinity();
    float minYield = std::numeric_limits<float>::infinity();
    uint8_t ductileMask = 0;
    for (int layer = 0; layer < Layers; ++layer) {
        const double depthShare = (layer + 0.5) / Layers;
        const double z = thicknessM * depthShare;
        const double temp = flerp(surfaceKelvin, lidBaseK, depthShare);
        const double tFloor = std::max(250.0, temp);
        const bool inFelsicCrust = z < crustDepth;
        const double pressurePa = inFelsicCrust
            ? CrustGradPaPerM * z
            : CrustGradPaPerM * crustDepth + LithoGradPaPerM * (z - crustDepth);
        const auto row = tempStrengthAt(temp);
        // Hirth & Kohlstedt (2003) Table 1 olivine creep applies strictly in the mantle lithosphere
        // (z >= crustDepth); continental felsic crust obeys Gleason & Tullis (1995) wet quartzite.
        double etaDisl = MaxProfileEta;
        double etaDiff = MaxProfileEta;
        if (!inFelsicCrust) {
            if (craton <= 0.0) {
                etaDisl = std::min(MaxProfileEta, row.wetDislEta0 * core::approx::exp(pressurePa * WetOlivineActVol * InvDislDenom / tFloor));
                etaDiff = std::min(MaxProfileEta, row.wetDiffEta0 * grainCubeScale * core::approx::exp(pressurePa * WetDiffActVol * InvGasConst / tFloor));
            } else if (craton >= 1.0) {
                etaDisl = std::min(MaxProfileEta, row.dryDislEta0 * core::approx::exp(pressurePa * DryOlivineActVol * InvDislDenom / tFloor));
                etaDiff = std::min(MaxProfileEta, row.dryDiffEta0 * grainCubeScale * core::approx::exp(pressurePa * DryDiffActVol * InvGasConst / tFloor));
            } else {
                const double wDisl = std::min(MaxProfileEta, row.wetDislEta0 * core::approx::exp(pressurePa * WetOlivineActVol * InvDislDenom / tFloor));
                const double dDisl = std::min(MaxProfileEta, row.dryDislEta0 * core::approx::exp(pressurePa * DryOlivineActVol * InvDislDenom / tFloor));
                const double wDiff = std::min(MaxProfileEta, row.wetDiffEta0 * grainCubeScale * core::approx::exp(pressurePa * WetDiffActVol * InvGasConst / tFloor));
                const double dDiff = std::min(MaxProfileEta, row.dryDiffEta0 * grainCubeScale * core::approx::exp(pressurePa * DryDiffActVol * InvGasConst / tFloor));
                etaDisl = blendOlivineEta(wDisl, dDisl, craton);
                etaDiff = blendOlivineEta(wDiff, dDiff, craton);
            }
        }
        // Keep Coulomb Byerlee/gouge yield separate from pressure-independent olivine Peierls
        // crystal plasticity (Mei et al. 2010) so Anderson faulting asymmetry acts only on Byerlee.
        const double etaQuartz = inFelsicCrust ? std::min(MaxProfileEta, row.quartzEta) : MaxProfileEta;
        const double tauIntact = byerleeThrustShearStressPa(poreFactor * pressurePa);
        const double tauGouge = std::min(tauIntact, petrology::MinFaultFriction * pressurePa * SqrtKpGouge);
        const double tauPeierls = inFelsicCrust ? MaxProfileEta : row.peierlsYield;
        const float fDisl = float(std::min(MaxProfileEta, etaDisl));
        const float fDiff = float(std::min(MaxProfileEta, etaDiff));
        const float fQuartz = float(std::min(MaxProfileEta, etaQuartz));
        const float fIntact = float(std::max(0.0, tauIntact));
        const float fGouge = float(std::max(0.0, tauGouge));
        const float fPeierls = float(std::max(0.0, tauPeierls));
        layers.etaDisl[size_t(layer)] = fDisl;
        layers.etaDiff[size_t(layer)] = fDiff;
        layers.etaQuartz[size_t(layer)] = fQuartz;
        layers.yieldIntact[size_t(layer)] = fIntact;
        layers.yieldGouge[size_t(layer)] = fGouge;
        layers.yieldPeierls[size_t(layer)] = fPeierls;
        if (fDisl < minEtaDisl) minEtaDisl = fDisl;
        if (fDiff < minEtaDiff) minEtaDiff = fDiff;
        if (fQuartz < minEtaQuartz) minEtaQuartz = fQuartz;
        if (double(fDisl) < ActiveMechanismCeiling || double(fQuartz) < ActiveMechanismCeiling
            || !(double(fDiff) > 0.0) || double(fDiff) < localCapThreshold) {
            ductileMask |= uint8_t(1u << layer);
        }
        const float fYieldBound = float(std::min(flerp(double(fGouge), double(fIntact), intactBlend), double(fPeierls)));
        if (fYieldBound < minYield) minYield = fYieldBound;
    }
    // Buck (2004); Bialas et al. (2010): sub-continental thermal excess above MantlePlumeExcessK
    // (Davies 1988; Sleep 1990) generates a buoyant basaltic magma column of height
    // (effAnomalyK - MantlePlumeExcessK) / SilicateSolidusDepthSlope (Nikolaou et al. 2019 Eq. A6)
    // cutting continental crust of thickness crustDepth.
    const double effAnomalyK = std::max(plumeAnomalyK, std::max(0.0, baseKelvin - petrology::PrimordialSolidusK));
    double magmaAssist = 0.0;
    if (crustDepth > 0.0 && effAnomalyK > mantle::MantlePlumeExcessK) {
        const double meltColumnM = (effAnomalyK - mantle::MantlePlumeExcessK) / petrology::SilicateSolidusDepthSlope;
        magmaAssist = std::clamp(meltColumnM / crustDepth, 0.0, 1.0);
    }
    meta.minEtaDisl = minEtaDisl;
    meta.minEtaDiff = minEtaDiff;
    meta.minEtaQuartz = minEtaQuartz;
    meta.minYield = minYield;
    meta.intactBlend = float(intactBlend);
    meta.valid = encodeMetaValid(magmaAssist, ByerleeHighExtensionRatio, dmg > 0.0);
    meta.ductileLayerMask = ductileMask;
}

LidStrengthProfile prepareLidStrengthProfile(double surfaceKelvin, double thicknessM, double friction,
                                             double cratonShare, double damage, double baseKelvin,
                                             double felsicM, double minMaxViscosity,
                                             double inheritedFaultYieldShare, double plumeAnomalyK) {
    LidStrengthProfile profile;
    prepareLidStrengthProfileInto(surfaceKelvin, thicknessM, friction, profile.meta, profile.layers,
                                  cratonShare, damage, baseKelvin, felsicM, minMaxViscosity,
                                  inheritedFaultYieldShare, plumeAnomalyK);
    return profile;
}

double lidViscosityForStrain(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                             double strainPerSecond, double extensionShare, double fabricYieldScale) {
    if (!meta.valid) return 0.0;
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double inverseRate = 0.5 / rate;
    const double cap = double(meta.localMaxViscosity);
    const double sigmaCap = 2.0 * cap * rate;
    const double anderson = effectiveExtensionRatio(meta, extensionShare);
    // Gouge friction (MinFaultFriction = 0.04) uses its own Mohr-Coulomb Anderson ratio (~0.923
    // in extension) rather than over-weakening by the intact mu = 0.60 ratio (~0.321).
    const double gougeAnderson = smoothAndersonBlend(1.0, GougeStrikeSlipRatio, GougeExtensionRatio, extensionShare);
    const double intactBlend = double(meta.intactBlend);
    const double fabricScale = std::clamp(fabricYieldScale, 0.0, 1.0);
    const uint8_t ductileMask = meta.ductileLayerMask;
    // Bit-identical cap fast-path matching smoothMinP8's r <= 0.125 exact cutoff across all 8 layers.
    const double minYieldRatio = std::min(anderson, gougeAnderson);
    if (double(meta.minYield) * minYieldRatio * fabricScale >= 8.0 * sigmaCap
        && (ductileMask == 0
            || evalDuctileCreepRates(2.5 * sigmaCap, double(meta.minEtaDiff),
                                     double(meta.minEtaDisl), double(meta.minEtaQuartz)).total() <= rate)) {
        return cap;
    }
    const double factor = (ductileMask != 0 && double(meta.minEtaDisl) < ActiveMechanismCeiling)
        ? strainFactor(rate) : 0.0;
    const double quartzRoot4 = (ductileMask != 0 && double(meta.minEtaQuartz) < ActiveMechanismCeiling)
        ? std::sqrt(std::sqrt(rate / ReferenceStrain)) : 0.0;
    double sum = 0.0;
    for (int layer = 0; layer < 8; ++layer) {
        const double gougeY = double(layers.yieldGouge[size_t(layer)]) * gougeAnderson;
        const double baseY = flerp(gougeY, double(layers.yieldIntact[size_t(layer)]) * anderson, intactBlend);
        const double coulombY = fabricScale < 1.0 ? std::max(gougeY, baseY * fabricScale) : baseY;
        const double yield = std::min(coulombY, double(layers.yieldPeierls[size_t(layer)]));
        if ((ductileMask & uint8_t(1u << layer)) == 0) {
            if (yield > 0.0 && sigmaCap > 0.0) {
                sum += std::min(cap, smoothMinP8(yield * inverseRate + PerzynaBackgroundEta, cap));
            }
        } else {
            sum += solveCappedDuctileViscosity(
                rate, inverseRate, cap, yield,
                double(layers.etaDiff[size_t(layer)]),
                double(layers.etaDisl[size_t(layer)]),
                double(layers.etaQuartz[size_t(layer)]),
                factor, quartzRoot4);
        }
    }
    return sum * (1.0 / 8.0);
}

double lidViscosityForStrain(const LidStrengthProfile& profile, double strainPerSecond,
                             double extensionShare, double fabricYieldScale) {
    return lidViscosityForStrain(profile.meta, profile.layers, strainPerSecond, extensionShare, fabricYieldScale);
}

void computeLidLengthSquaredBatch(int begin, int end, const double* cachedLid,
                                  const LidStrain* rates, const LidStrengthMeta* metas,
                                  const LidStrengthLayers* layers, double* outLengthSquared,
                                  const double* fabricYieldScale) {
    constexpr double InvJulianYear = 1.0 / astronomy::JulianYear;
    constexpr double InvBasalDrag = 1.0 / petrology::BasalDrag;
    for (int i = begin; i < end; ++i) {
        const double thickness = cachedLid[size_t(i)];
        if (thickness <= 0.0) {
            outLengthSquared[size_t(i)] = 0.0;
            continue;
        }
        const LidStrain& r = rates[size_t(i)];
        const double extShare = andersonExtensionShare(r.divergence, r.strain);
        const double fScale = fabricYieldScale ? fabricYieldScale[size_t(i)] : 1.0;
        const double visc = lidViscosityForStrain(metas[size_t(i)], layers[size_t(i)],
                                                  r.strain * InvJulianYear, extShare, fScale);
        outLengthSquared[size_t(i)] = thickness * visc * InvBasalDrag;
    }
}

} // namespace derivean::rheology
