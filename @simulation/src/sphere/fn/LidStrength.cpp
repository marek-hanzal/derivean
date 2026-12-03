// Lithospheric yield-strength envelope (374 lines): unified 2 K L1 lookup for olivine creep,
// wet-quartz lower-crustal creep, and smooth Mei/Evans-Goetze Peierls plasticity plus damage kinetics.
#include "sphere/fn/LidStrength.hpp"

#include "astronomy/constant/Sky.hpp"
#include "chronology/constant/Timeline.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/constant/Mantle.hpp"
#include "sphere/fn/LidMomentum.hpp"
#include "sphere/fn/PlanetHeat.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::sim {
namespace {

constexpr double CohesionPa = 5.0e6;
constexpr double ReferenceStrain = 1.0e-15;
constexpr double MinimumStrain = 1.0e-18;
// Rigid plate interiors (~1.5e24 Pa s oceanic, up to ~4.5e24 Pa s intact cratons;
// Flesch et al. 2000; Rudi et al. 2020) give 10^3-10^4x plate-to-fault viscosity contrast.
constexpr double MaximumViscosity = 1.5e24;
// Anderson (1951) exact Coulomb normal-vs-thrust faulting ratio:
// σ_ext / σ_comp = (1 - sin φ) / (1 + sin φ) with sin φ = μ / sqrt(1 + μ²).
// For dry continents (μ = 0.55) -> 0.35; for intact hydrated ocean (μ = 0.25) -> 0.61
// (preventing artificial 2x tensile weakening of oceanic plates under slab pull).
// Under hot sub-continental plumes/blanketing (Buck 2004; Bialas et al. 2010),
// basaltic dike intrusion lowers effective extensional yield toward MagmaAssistedExtensionRatio.
constexpr double MagmaAssistedExtensionRatio = 0.065;
constexpr double MagmaRiftOnsetAnomalyK = MantlePlumeExcessK + 15.0; // +95 K thermal excess
constexpr double MagmaRiftSpanK = 100.0;
// Fault-zone bandwidth regularization: shear-zone strain rate scales as Δv / h, so normalizing
// volumetric plastic work by RefFaultCellM / max(FaultZoneWidthM, h) enforces mesh invariance
// across L4/L5/L6 (constant fracture energy per unit fault area G_c).
constexpr double FaultZoneWidthM = 20'000.0;
constexpr double RefFaultCellM = 400'000.0;

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

inline double andersonExtensionRatioFor(double friction) {
    const double mu = std::max(0.0, friction);
    const double sinPhi = mu / std::sqrt(1.0 + mu * mu);
    return std::clamp((1.0 - sinPhi) / (1.0 + sinPhi), 0.15, 1.0);
}

inline uint32_t encodeMetaValid(double magmaAssist, double andersonExt) {
    const uint32_t qAssist = uint32_t(std::lround(std::clamp(magmaAssist, 0.0, 1.0) * 32767.0));
    const uint32_t qExt = uint32_t(std::lround(std::clamp(andersonExt, 0.0, 1.0) * 32767.0));
    return 1u | (qAssist << 1) | (qExt << 16);
}

inline double decodeMagmaAssist(uint32_t valid) {
    return double((valid >> 1) & 0x7FFFu) * (1.0 / 32767.0);
}

inline double decodeAndersonExt(uint32_t valid) {
    return double((valid >> 16) & 0x7FFFu) * (1.0 / 32767.0);
}

inline double effectiveExtensionRatio(const LidStrengthMeta& meta, double extensionShare) {
    const double ext = std::clamp(extensionShare, 0.0, 1.0);
    const double baseExt = decodeAndersonExt(meta.valid);
    const double baseRatio = flerp(1.0, baseExt, ext);
    const double assist = decodeMagmaAssist(meta.valid);
    if (!(assist > 0.0) || ext <= 0.5) return baseRatio;
    const double extOnly = 2.0 * (ext - 0.5);
    const double magmaTarget = flerp(baseExt, std::min(baseExt, MagmaAssistedExtensionRatio), assist);
    return flerp(baseRatio, magmaTarget, extOnly);
}
constexpr double DamageYieldDrop = 0.985;
// Bercovici & Ricard (2014) plastic-work damage scale and intact grain-size nucleation threshold.
constexpr double DamageWorkScaleJm3 = 8.0e6;
constexpr double IntactDamageWorkFloorWm3 = 1.5e-8;
constexpr double StressExponent = 3.5;
constexpr double StrainExponent = 1.0 / StressExponent - 1.0;
constexpr double MaxProfileEta = 1.0e30;

struct TempStrengthRow {
    double olivineEta{};
    double quartzEta{};
    double peierlsYield{};
};

double computePeierlsYieldPa(double kelvin) {
    // Low-temperature olivine Peierls plasticity with quadratic stress prefactor
    // (Evans & Goetze 1979; Kohlstedt et al. 1995; Mei et al. 2010 Eq. 4):
    //   ε̇_P = A_P (σ / σ_P0)² exp[-(E_P / R T) (1 - σ / σ_P0)²]
    // Solving g(x) = 2 ln(x) - α (1 - x)² + ln(A_P / ε̇_ref) = 0 for x = σ / σ_P0 ∈ (0, 1)
    // yields a unique, C^∞-smooth, strictly positive yield stress for all T > 0 (zero cliff at 1054 K).
    constexpr double SigmaP0 = 8.5e9;
    constexpr double EpOverR = 540'000.0 / 8.314462618;
    constexpr double LogRateRatio = 61.608; // ln(5.7e11 / 1e-15)
    const double alpha = EpOverR / std::max(150.0, kelvin);
    double x = alpha > LogRateRatio ? std::max(0.05, 1.0 - std::sqrt(LogRateRatio / alpha)) : 0.05;
    for (int it = 0; it < 10; ++it) {
        const double omx = 1.0 - x;
        const double g = 2.0 * exact::log(x) - alpha * omx * omx + LogRateRatio;
        const double dg = 2.0 / x + 2.0 * alpha * omx;
        const double next = std::clamp(x - g / dg, 1.0e-7, 0.999999);
        if (std::abs(next - x) <= 1.0e-10 * x) { x = next; break; }
        x = next;
    }
    constexpr double PeierlsTransitionPa = 150.0e6;
    return exact::hypot(SigmaP0 * x, PeierlsTransitionPa);
}

// Single 851-entry 2 K lookup table (~20.4 KB, L1-resident) combining dry olivine creep
// (Hunter & Watts 2016), wet quartz lower-crustal creep (Gleason & Tullis 1995; Burov & Watts 2006),
// and Mei et al. (2010) / Evans & Goetze (1979) Peierls plasticity.
TempStrengthRow tempStrengthAt(double kelvin) {
    constexpr int ColdK = 200, HotK = 1900, StepK = 2;
    constexpr size_t Count = size_t((HotK - ColdK) / StepK + 1);
    static const auto table = [] {
        constexpr double OlivineActK = 530'000.0 / (StressExponent * 8.314462618);
        constexpr double OlivineRefK = 1250.0;
        constexpr double QuartzActK = 154'000.0 / (3.0 * 8.314462618);
        constexpr double QuartzRefK = 850.0;
        // Quartz-feldspar continental lower-crustal aggregate (~8e21 Pa s at 850 K, ~125x
        // softer than dry olivine while resisting self-weight pancake collapse of 35 km
        // continents; Gleason & Tullis 1995; Burov & Watts 2006; Burgmann & Dresen 2008).
        constexpr double QuartzRefEta = 8.0e21;
        std::array<TempStrengthRow, Count> result{};
        for (size_t i = 0; i < Count; ++i) {
            const double t = ColdK + double(i) * StepK;
            const double tQ = std::max(250.0, t);
            result[i] = {
                std::min(MaxProfileEta, LithosphereViscosity * exact::exp(OlivineActK * (1.0 / t - 1.0 / OlivineRefK))),
                std::min(MaxProfileEta, QuartzRefEta * exact::exp(QuartzActK * (1.0 / tQ - 1.0 / QuartzRefK))),
                computePeierlsYieldPa(t),
            };
        }
        return result;
    }();
    const double bin = (std::clamp(kelvin, double(ColdK), double(HotK)) - ColdK) / StepK;
    const size_t i = std::min(size_t(bin), Count - 2);
    const double f = bin - double(i);
    const auto& lo = table[i];
    const auto& hi = table[i + 1];
    return {flerp(lo.olivineEta, hi.olivineEta, f),
            flerp(lo.quartzEta, hi.quartzEta, f),
            flerp(lo.peierlsYield, hi.peierlsYield, f)};
}

double strainFactor(double rate) {
    constexpr int Octaves = 24;
    constexpr int Intervals = 32;
    constexpr double tableRange = double(1u << Octaves);
    const double reduced = rate / MinimumStrain;
    if (reduced >= tableRange) return exact::pow(rate / ReferenceStrain, StrainExponent);
    struct Table {
        std::array<double, Octaves> exponent;
        std::array<double, Intervals + 1> mantissa;
    };
    static const Table table = [] {
        Table result;
        for (int i = 0; i < Octaves; ++i)
            result.exponent[i] = exact::pow(std::ldexp(MinimumStrain / ReferenceStrain, i), StrainExponent);
        for (int i = 0; i <= Intervals; ++i)
            result.mantissa[i] = exact::pow(1.0 + double(i) / Intervals, StrainExponent);
        return result;
    }();
    const uint64_t bits = std::bit_cast<uint64_t>(reduced);
    const int exponent = int((bits >> 52) & 0x7FFu) - 1023;
    const double mantissa = double(bits & 0x000FFFFFFFFFFFFFULL) * (1.0 / double(1ULL << 52));
    const double position = mantissa * Intervals;
    const int interval = std::min(int(position), Intervals - 1);
    return table.exponent[exponent] * flerp(table.mantissa[interval], table.mantissa[interval + 1], position - interval);
}

} // namespace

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
    const double lidBaseK = std::min(PrimordialSolidusK, std::max({baseKelvin, surfaceKelvin, 150.0}));
    // Intact cratonic shields have higher dry-olivine creep viscosity and friction
    // (Hirth & Kohlstedt 1996; Lenardic et al. 2003). Both scalar damage and inherited
    // localized fault slip respect the physical fault-gouge friction floor (MinFaultFriction = 0.04;
    // Saffer & Tobin 2011; Gao & Wang 2014; Li & Gurnis 2024) rather than dropping oceanic yield
    // to 0.00375 and tearing back-trench cells.
    const double frictionFloorShare = std::min(1.0, MinFaultFriction / std::max(MinFaultFriction, friction));
    const double damageWeakening = 1.0 - DamageYieldDrop * dmg;
    const double brittleDamageWeakening = flerp(1.0, frictionFloorShare, dmg);
    const double brittleWeakening = std::min(brittleDamageWeakening,
                                             std::clamp(inheritedFaultYieldShare, frictionFloorShare, 1.0));
    const double creepBoost = (1.0 + 10.0 * craton) / (1.0 + 999.0 * dmg);
    const double yieldBoost = (1.0 + 0.35 * craton) * brittleWeakening;
    const double quartzScale = (1.0 + 4.0 * craton) * damageWeakening;
    const double baseCap = std::max(MaximumViscosity, minMaxViscosity);
    meta.localMaxViscosity = float(std::min(MaxProfileEta, baseCap * (1.0 + 2.0 * craton) / (1.0 + 99.0 * dmg)));
    const double effFriction = friction * brittleWeakening;
    const double frictionGradient = friction * yieldBoost * MantleDensity * Gravity;
    const double cohesion = CohesionPa * yieldBoost;
    const double crustDepth = std::max(0.0, felsicM);
    float minEta = std::numeric_limits<float>::infinity();
    float minYield = std::numeric_limits<float>::infinity();
    for (int layer = 0; layer < Layers; ++layer) {
        const double depthShare = (layer + 0.5) / Layers;
        const double z = thicknessM * depthShare;
        const double temp = flerp(surfaceKelvin, lidBaseK, depthShare);
        const auto row = tempStrengthAt(temp);
        double eta = row.olivineEta * creepBoost;
        if (z < crustDepth) eta = std::min(eta, row.quartzEta * quartzScale);
        const double byerlee = cohesion + frictionGradient * z;
        const double peierls = row.peierlsYield * yieldBoost;
        const float fEta = float(std::min(MaxProfileEta, eta));
        const float fYield = float(std::max(cohesion * 0.25, std::min(byerlee, peierls)));
        layers.eta[size_t(layer)] = fEta;
        layers.yield[size_t(layer)] = fYield;
        if (fEta < minEta) minEta = fEta;
        if (fYield < minYield) minYield = fYield;
    }
    const double felsicShare = std::clamp((crustDepth - 8'000.0) / 12'000.0, 0.0, 1.0);
    const double effAnomalyK = std::max(plumeAnomalyK, std::max(0.0, baseKelvin - PrimordialSolidusK));
    const double magmaAssist = felsicShare * std::clamp((effAnomalyK - MagmaRiftOnsetAnomalyK) / MagmaRiftSpanK, 0.0, 1.0);
    meta.minEta = minEta;
    meta.minYield = minYield;
    meta.valid = encodeMetaValid(magmaAssist, andersonExtensionRatioFor(effFriction));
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

double lidExtensionalYieldForceNPerM(const LidStrengthMeta& meta, const LidStrengthLayers& layers, double thicknessM) {
    if (!meta.valid || !(thicknessM > 0.0)) return 0.0;
    const double anderson = effectiveExtensionRatio(meta, 1.0);
    const double dz = thicknessM * (1.0 / 8.0);
    // Depth-integrated tensile strength at characteristic plate-margin strain rate (1e-15 s^-1).
    double force = 0.0;
    for (int layer = 0; layer < 8; ++layer) {
        const double ductileStress = 2.0 * double(layers.eta[size_t(layer)]) * ReferenceStrain;
        const double plasticStress = double(layers.yield[size_t(layer)]) * anderson;
        force += std::min(ductileStress, plasticStress) * dz;
    }
    return force;
}

double lidViscosityForStrain(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                             double strainPerSecond, double extensionShare) {
    if (!meta.valid) return 0.0;
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double factor = strainFactor(rate);
    const double inverseRate = 0.5 / rate;
    const double cap = double(meta.localMaxViscosity);
    const double anderson = effectiveExtensionRatio(meta, extensionShare);
    // Bit-identical cap fast-path: if the softest layer still exceeds cap, all 8 layers clamp to cap
    // and (8 * cap) * (1/8) == cap exactly in IEEE-754 (never touches the 64 B layers cache line).
    if (double(meta.minEta) * factor >= cap && (double(meta.minYield) * anderson) * inverseRate >= cap)
        return cap;
    double sum = 0.0;
    for (int layer = 0; layer < 8; ++layer) {
        const double ductile = double(layers.eta[size_t(layer)]) * factor;
        const double plastic = (double(layers.yield[size_t(layer)]) * anderson) * inverseRate;
        sum += std::min({ductile, plastic, cap});
    }
    return sum * (1.0 / 8.0);
}

double lidViscosityForStrain(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare) {
    return lidViscosityForStrain(profile.meta, profile.layers, strainPerSecond, extensionShare);
}

void computeLidLengthSquaredBatch(int begin, int end, const double* cachedLid,
                                  const LidStrain* rates, const LidStrengthMeta* metas,
                                  const LidStrengthLayers* layers, double* outLengthSquared) {
    constexpr double InvJulianYear = 1.0 / JulianYear;
    constexpr double InvBasalDrag = 1.0 / BasalDrag;
    for (int i = begin; i < end; ++i) {
        const double thickness = cachedLid[size_t(i)];
        if (thickness <= 0.0) {
            outLengthSquared[size_t(i)] = 0.0;
            continue;
        }
        const LidStrain& r = rates[size_t(i)];
        const double extShare = (r.strain > 1.0e-18)
            ? std::clamp(0.5 + 0.5 * (r.divergence / r.strain), 0.0, 1.0)
            : 0.5;
        const double visc = lidViscosityForStrain(metas[size_t(i)], layers[size_t(i)],
                                                  r.strain * InvJulianYear, extShare);
        outLengthSquared[size_t(i)] = thickness * visc * InvBasalDrag;
    }
}

LidPlasticResponse lidPlasticResponse(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                                      double strainPerSecond, double extensionShare) {
    if (!meta.valid || !(strainPerSecond > 0.0)) return {};
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double inverseRate = 0.5 / rate;
    const double cap = double(meta.localMaxViscosity);
    const double anderson = effectiveExtensionRatio(meta, extensionShare);
    // Bit-identical cap fast-path: if even the weakest layer has plastic >= cap,
    // no layer can satisfy plastic < std::min(ductile, cap).
    if ((double(meta.minYield) * anderson) * inverseRate >= cap) return {};
    const double factor = strainFactor(rate);
    double strainSum = 0.0;
    double workSum = 0.0;
    for (int layer = 0; layer < 8; ++layer) {
        const double eta = double(layers.eta[size_t(layer)]);
        const double ductile = eta * factor;
        const double yield = double(layers.yield[size_t(layer)]) * anderson;
        const double plastic = yield * inverseRate;
        if (plastic < std::min(ductile, cap)) {
            const double atCap = cap > 0.0 ? yield / (2.0 * cap) : 0.0;
            const double ratio = yield / (2.0 * eta * ReferenceStrain);
            const double atDuctile = ratio < 1.0e6
                ? ReferenceStrain * ratio * ratio * ratio * std::sqrt(ratio)
                : std::numeric_limits<double>::infinity();
            const double excessRate = std::max(0.0, strainPerSecond - std::max(atCap, atDuctile));
            strainSum += excessRate;
            workSum += yield * excessRate;
        }
    }
    return {strainSum * (1.0 / 8.0), workSum * (1.0 / 8.0)};
}

LidPlasticResponse lidPlasticResponse(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare) {
    return lidPlasticResponse(profile.meta, profile.layers, strainPerSecond, extensionShare);
}

LidDamageEvolution lidDamageEvolution(const LidStrengthMeta& meta, const LidStrengthLayers& layers,
                                      double strainPerSecond, double extensionShare,
                                      double surfaceKelvin, double baseKelvin, double currentDamage,
                                      double dtYears, double magmaShare, double cellSpacingM) {
    const double old = std::clamp(currentDamage, 0.0, 1.0);
    const auto resp = lidPlasticResponse(meta, layers, strainPerSecond, extensionShare);
    const double baseExt = std::max(0.15, decodeAndersonExt(meta.valid));
    const double extRatio = effectiveExtensionRatio(meta, extensionShare);
    const double magmaWorkScale = std::min(1.0, extRatio / baseExt);
    // Mesh-invariant fault-zone bandwidth normalization: for fixed slip speed Δv across a
    // 1-cell fault band, volumetric dissipation Ψ ~ τ_y (Δv/h) scales as 1/h, so normalizing
    // thresholds by RefFaultCellM / max(FaultZoneWidthM, h) enforces constant fracture energy
    // per unit fault area G_c across L4/L5/L6.
    const double workMeshScale = cellSpacingM > 0.0
        ? RefFaultCellM / std::max(FaultZoneWidthM, cellSpacingM) : 1.0;
    const double workFloorWm3 = IntactDamageWorkFloorWm3 * workMeshScale * magmaWorkScale * (1.0 - DamageYieldDrop * old);
    const double netWorkWm3 = std::max(0.0, resp.plasticWorkWm3 - workFloorWm3);
    if (old == 0.0 && netWorkWm3 == 0.0)
        return {resp.plasticStrainPerSecond, resp.plasticWorkWm3, 0.0, 0.0, 0.0, 0.0};
    // Magmatic dike overpressure supplies (1 - magmaWorkScale) of the fracture stress in warm rifts
    // and thermally/hydraulically fractures intact rock bridges at ~2x lower strain work
    // (Buck 2004; Ebinger & Casey 2001; Bercovici & Ricard 2014, credits/planet.md).
    const double assist = decodeMagmaAssist(meta.valid);
    const double extOnly = std::clamp(2.0 * (std::clamp(extensionShare, 0.0, 1.0) - 0.5), 0.0, 1.0);
    const double dikeRuptureScale = flerp(1.0, 0.5, assist * extOnly);
    const double damageRate = (netWorkWm3 * JulianYear / (DamageWorkScaleJm3 * workMeshScale * magmaWorkScale * dikeRuptureScale))
        * std::clamp(1.0 - magmaShare, 0.0, 1.0);
    const double recoveryRate = lidDamageRecoveryPerYear(surfaceKelvin, baseKelvin);
    const double totalRate = damageRate + recoveryRate;
    const double equilibrium = totalRate > 0.0 ? damageRate / totalRate : 0.0;
    const double next = dtYears > 0.0
        ? equilibrium + (old - equilibrium) * approx::exp(-totalRate * dtYears)
        : old;
    return {resp.plasticStrainPerSecond, resp.plasticWorkWm3, damageRate, recoveryRate, equilibrium, next};
}

LidDamageEvolution lidDamageEvolution(const LidStrengthProfile& profile, double strainPerSecond, double extensionShare,
                                      double surfaceKelvin, double baseKelvin, double currentDamage,
                                      double dtYears, double magmaShare, double cellSpacingM) {
    return lidDamageEvolution(profile.meta, profile.layers, strainPerSecond, extensionShare,
                              surfaceKelvin, baseKelvin, currentDamage, dtYears, magmaShare, cellSpacingM);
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

double basalLidViscosity() {
    return tempStrengthAt(PrimordialSolidusK).olivineEta;
}

double lidRootViscosity(double cratonShare) {
    constexpr double MidRootKelvin = 1350.0;
    return tempStrengthAt(MidRootKelvin).olivineEta * flerp(1.0, 3.0, std::clamp(cratonShare, 0.0, 1.0));
}

double lidDamageRecoveryPerYear(double surfaceKelvin, double baseKelvin) {
    constexpr double activationKelvin = 300'000.0 / MolarGasConstant;
    constexpr double referenceMidpointK = 0.5 * (288.0 + PrimordialSolidusK);
    constexpr double referenceTimeYears = 160.0 * Myr;
    const double lidBaseK = std::min(PrimordialSolidusK, std::max({baseKelvin, surfaceKelvin, 150.0}));
    const double midpointK = 0.5 * (std::max(surfaceKelvin, 0.0) + lidBaseK);
    return approx::exp(activationKelvin * (1.0 / referenceMidpointK - 1.0 / midpointK)) / referenceTimeYears;
}

} // namespace derivean::sim
