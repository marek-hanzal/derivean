#include "sphere/fn/LidStrength.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/PlanetHeat.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::sim {
namespace {

constexpr double CohesionPa = 5.0e6;
constexpr double ReferenceStrain = 1.0e-15;
constexpr double MinimumStrain = 1.0e-18;
// 3.2e23 Pa s keeps oceanic plates mobile (~3-5 cm/yr) even as the mature lithosphere thickens
// past 60 km (Flesch et al. 2000; England & Molnar 1997), while intact cratons reach ~1.9e24 Pa s.
constexpr double MaximumViscosity = 3.2e23;
// Confining-pressure Byerlee friction increases with actual depth z through the upper ~50 km
// seismogenic/semi-brittle zone (< ~700 °C; Kohlstedt et al. 1995; Zhong & Watts 2013), above the
// Peierls plateau and ductile lower lithosphere.
constexpr double BrittleDepthCapM = 50'000.0;
constexpr double StressExponent = 3.5;
constexpr double StrainExponent = 1.0 / StressExponent - 1.0;

double referenceViscosity(double kelvin) {
    // Olivine dislocation creep at the reference strain rate. The temperature
    // exponent is E/n (Hunter & Watts 2016, Table 3, credits/planet.md).
    constexpr double activationKelvin = 530'000.0 / (StressExponent * 8.314462618);
    constexpr double referenceKelvin = 1250.0;
    constexpr int ColdK = 200, HotK = 1900, StepK = 2;
    static const auto table = [] {
        std::array<double, (HotK - ColdK) / StepK + 1> result{};
        for (size_t i = 0; i < result.size(); ++i) {
            const double t = ColdK + double(i) * StepK;
            result[i] = LithosphereViscosity * exact::exp(activationKelvin * (1.0 / t - 1.0 / referenceKelvin));
        }
        return result;
    }();
    const double bin = (std::clamp(kelvin, double(ColdK), double(HotK)) - ColdK) / StepK;
    const size_t i = std::min(size_t(bin), table.size() - 2);
    return std::lerp(table[i], table[i + 1], bin - double(i));
}

double strainFactor(double rate) {
    // Separate the binary exponent from the significand. One small table
    // spans the strain range resolved by a geological sheet solve.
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
    return table.exponent[exponent] * std::lerp(table.mantissa[interval], table.mantissa[interval + 1], position - interval);
}

} // namespace

LidStrengthProfile prepareLidStrengthProfile(double surfaceKelvin, double thicknessM, double friction,
                                             double cratonShare, double damage) {
    LidStrengthProfile profile;
    if (thicknessM <= 0.0) return profile;
    constexpr int Layers = 8;
    const double craton = std::clamp(cratonShare, 0.0, 1.0);
    const double dmg = std::clamp(damage, 0.0, 1.0);
    // Intact wet oceanic lithosphere uses effective mobile-lid Byerlee friction
    // (~0.028, cohesion ~5 MPa; Kohlstedt et al. 1995; Moresi & Solomatov 1998;
    // Tackley 2000, Fig. 3; Coltice et al. 2019), keeping oceanic plate interiors rigid
    // while dehydrated cratonic shields are 3.5x stronger in yield (~0.098; Lenardic et al. 2003)
    // and ~20x stiffer in olivine dislocation creep (Hirth & Kohlstedt 1996). Grain-size
    // and pore-fluid damage weakens mature plate boundaries by 90% down to ~0.0028
    // (Bercovici & Ricard 2014; Gao & Wang 2014), focusing strain into narrow ridges & trenches.
    const double effectiveDmg = dmg * (1.0 - 0.55 * craton);
    const double creepBoost = (1.0 + 20.0 * craton) / (1.0 + 99.0 * effectiveDmg);
    const double yieldBoost = (1.0 + 2.5 * craton) * (1.0 - 0.90 * effectiveDmg);
    profile.localMaxViscosity = MaximumViscosity * (1.0 + 5.0 * craton);
    const double brittleDepth = BrittleDepthCapM * (1.0 + 0.50 * craton);
    const double frictionGradient = friction * yieldBoost * MantleDensity * Gravity;
    const double cohesion = CohesionPa * yieldBoost;
    for (int layer = 0; layer < Layers; ++layer) {
        const double depthShare = (layer + 0.5) / Layers;
        const double temp = std::lerp(surfaceKelvin, PrimordialSolidusK, depthShare);
        const double effectiveDepth = std::min(thicknessM * depthShare, brittleDepth);
        profile.eta[size_t(layer)] = referenceViscosity(temp) * creepBoost;
        profile.yield[size_t(layer)] = cohesion + frictionGradient * effectiveDepth;
    }
    profile.valid = true;
    return profile;
}

double lidViscosityForStrain(const LidStrengthProfile& profile, double strainPerSecond) {
    if (!profile.valid) return 0.0;
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double factor = strainFactor(rate);
    const double inverseRate = 0.5 / rate;
    const double cap = profile.localMaxViscosity;
    double sum = 0.0;
    for (int layer = 0; layer < 8; ++layer) {
        const double ductile = profile.eta[size_t(layer)] * factor;
        const double plastic = profile.yield[size_t(layer)] * inverseRate;
        sum += std::min({ductile, plastic, cap});
    }
    return sum * (1.0 / 8.0);
}

double lidPlasticStrainForStrain(const LidStrengthProfile& profile, double strainPerSecond) {
    if (!profile.valid) return 0.0;
    const double rate = std::max(MinimumStrain, strainPerSecond);
    const double factor = strainFactor(rate);
    const double inverseRate = 0.5 / rate;
    const double cap = profile.localMaxViscosity;
    double sum = 0.0;
    for (int layer = 0; layer < 8; ++layer) {
        const double eta = profile.eta[size_t(layer)];
        const double ductile = eta * factor;
        const double yield = profile.yield[size_t(layer)];
        const double plastic = yield * inverseRate;
        if (plastic < std::min(ductile, cap)) {
            const double ratio = yield / (2.0 * eta * ReferenceStrain);
            const double atYield = ReferenceStrain * ratio * ratio * ratio * std::sqrt(ratio);
            sum += std::max(0.0, strainPerSecond - atYield);
        }
    }
    return sum * (1.0 / 8.0);
}

LidStrength conductiveLidStrength(double surfaceKelvin, double thicknessM, double friction, double strainPerSecond,
                                  double cratonShare, double damage) {
    const auto profile = prepareLidStrengthProfile(surfaceKelvin, thicknessM, friction, cratonShare, damage);
    if (!profile.valid) return {};
    return {lidViscosityForStrain(profile, strainPerSecond), lidPlasticStrainForStrain(profile, strainPerSecond)};
}

double basalLidViscosity() {
    return referenceViscosity(PrimordialSolidusK);
}

double lidRootViscosity(double cratonShare) {
    // Unstable Rayleigh-Taylor dripping nucleates across the lower lithospheric
    // thermal boundary layer (1200-1500 K, midpoint 1350 K; Conrad & Molnar 1997, §3.2).
    // Dehydrated cratonic keels are ~3x stiffer than damp oceanic roots (Hirth & Kohlstedt 1996;
    // Lenardic et al. 2003; Jordan 1978), sustaining ~220 km shields vs ~92 km oceanic lids.
    constexpr double MidRootKelvin = 1350.0;
    return referenceViscosity(MidRootKelvin) * std::lerp(1.0, 3.0, std::clamp(cratonShare, 0.0, 1.0));
}

double lidDamageRecoveryPerYear(double surfaceKelvin) {
    // Bercovici & Ricard (2014), Methods, credits/planet.md. The column's
    // scalar damage uses the mid-lid temperature and grain-growth activation.
    constexpr double activationKelvin = 300'000.0 / 8.314462618;
    constexpr double referenceMidpointK = 0.5 * (288.0 + PrimordialSolidusK);
    constexpr double referenceTimeYears = 160.0 * Myr;
    const double midpointK = 0.5 * (std::max(surfaceKelvin, 0.0) + PrimordialSolidusK);
    return exact::exp(activationKelvin * (1.0 / referenceMidpointK - 1.0 / midpointK)) / referenceTimeYears;
}

} // namespace derivean::sim
