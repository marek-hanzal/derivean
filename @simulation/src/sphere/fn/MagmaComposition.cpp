#include "sphere/fn/MagmaComposition.hpp"

#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "sphere/fn/MeltHeat.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {
namespace {

double partialMeltSilica(double sourceSilica, double meltFraction) {
    // Mass balance for a bulk equilibrium extraction: C0 = F*Cl + (1-F)*Cs.
    // Cs/Cl is a constant effective partition coefficient for this one-oxide model.
    constexpr double SolidToMeltSilica = 0.90;
    return sourceSilica / std::lerp(SolidToMeltSilica, 1.0, std::clamp(meltFraction, 0.0, 1.0));
}

} // namespace

double seedPrimitiveSilica(uint64_t seed) {
    // The 45 wt% bulk-silicate Earth reference is McDonough and Sun (1995), Table 4.
    // The small interplanet variation is applied once to the well-mixed primordial ocean.
    return ranged(hash(stream(seed, 0x53494c494341ULL), 1), 0.445, 0.455);
}

double primordialMeltFraction(double surfaceKelvin, double mantleAnomalyK) {
    // A near-surface phase interval spanning first melt in basaltic components through
    // the fully molten Mg-rich primitive reservoir. Only a fraction of deep thermal relief reaches the surface.
    constexpr double firstMeltK = definition::Basalt.solidus;
    constexpr double lastSolidK = definition::Komatiite.liquidus;
    const double localKelvin = surfaceKelvin + 0.35 * mantleAnomalyK;
    return std::clamp((localKelvin - firstMeltK) / (lastSolidK - firstMeltK), 0.0, 1.0);
}

double primordialMeltSilica(double primitiveSilica, double meltFraction) {
    return partialMeltSilica(primitiveSilica, meltFraction);
}

bool primordialMeltExposed(uint64_t seed, Vec3 u, double meltFraction) {
    if (meltFraction <= 0.35) return false;
    // Multi-scale brittle fracture perturbation (~75 m and ~24 m) breaks up macro lake/fissure edges
    // so floating Hadean crust plates meet open magma along organic jagged margins, not straight lines.
    const double edgeBreak = 0.14 * gradientNoise3(seed ^ 0x3c9cULL, u.x * 85000.0, u.y * 85000.0, u.z * 85000.0)
                           + 0.07 * gradientNoise3(seed ^ 0x4dadULL, u.x * 260000.0, u.y * 260000.0, u.z * 260000.0);
    const double fissure = std::abs(gradientNoise3(seed ^ 0x1a7aULL, u.x * 14000.0, u.y * 14000.0, u.z * 14000.0) + edgeBreak * 0.65);
    const double lake = gradientNoise3(seed ^ 0x2b8bULL, u.x * 2200.0, u.y * 2200.0, u.z * 2200.0) + edgeBreak;
    const double opening = std::lerp(0.25, 0.80, (meltFraction - 0.35) / 0.65);
    return fissure < 0.24 * opening || lake < opening * 1.15 - 0.55;
}

double primordialCrustDepth(double meltFraction) {
    // Convective renewal sets the exposure age of intact crust. Open melt has no lid.
    // Thickening after the surviving melt loses connectivity is handled by the planetary cooling model.
    return meltCrustDepth(std::lerp(30.0 * 86400.0, 8.0 * 3600.0, meltFraction));
}

double chamberMeltSilica(double primitiveSilica, double basaltM3, double felsicM3,
                         double mantleAnomalyK, bool volcanicArc) {
    const double meltFraction = std::clamp(0.16 + mantleAnomalyK / 1800.0, 0.06, 0.30);
    const double mafic = partialMeltSilica(primitiveSilica, meltFraction);
    if (!volcanicArc) return mafic;

    // Rooyakkers et al. (2022), credits/volcanism.md: recharge can mix a mafic melt with evolved crustal melt.
    // The finite crustal reservoirs set the catchment mixture. Melt availability stands in for local fertility.
    constexpr double crustalMelt = 0.705;
    const double maficMass = basaltM3 * definition::Basalt.density * 0.24;
    const double felsicMass = felsicM3 * definition::Granite.density * 0.14;
    const double mass = maficMass + felsicMass;
    return mass > 0.0 ? (maficMass * mafic + felsicMass * crustalMelt) / mass : mafic;
}

Material volcanicRock(double silicaMassFraction) {
    // Subalkaline line of the Le Bas et al. (1986) total alkali-silica diagram.
    // The primordial end member is Mg-rich and uses an ultramafic extrusive lithology.
    if (silicaMassFraction < 0.46) return Material::Komatiite;
    if (silicaMassFraction < 0.52) return Material::Basalt;
    if (silicaMassFraction < 0.57) return Material::BasalticAndesite;
    if (silicaMassFraction < 0.63) return Material::Andesite;
    if (silicaMassFraction < 0.69) return Material::Dacite;
    return Material::Rhyolite;
}

} // namespace derivean::sim
