#include "sphere/fn/MagmaComposition.hpp"

#include "mantle/constant/Mantle.hpp"
#include "core/fn/Hash.hpp"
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
    return core::ranged(core::hash(core::stream(seed, 0x53494c494341ULL), 1), 0.445, 0.455);
}

double primordialMeltFraction(double surfaceKelvin) {
    return std::clamp((surfaceKelvin - mantle::PrimordialSolidusK) / (mantle::PrimordialLiquidusK - mantle::PrimordialSolidusK), 0.0, 1.0);
}

double primordialMeltSilica(double primitiveSilica, double meltFraction) {
    return partialMeltSilica(primitiveSilica, meltFraction);
}

double primordialMeltExposure(double meltFraction) {
    // Use the local material phase. A connected melt becomes exposed as the
    // solid framework gives way, with a transition for partially molten cells.
    return std::clamp((meltFraction - 0.35) / 0.30, 0.0, 1.0);
}

double chamberMeltSilica(double primitiveSilica, double basaltM3, double felsicM3,
                         double mantleAnomalyK, bool volcanicArc,
                         double solvedMeltFraction, double activeFelsicMeltM3) {
    const double meltFraction = solvedMeltFraction > 0.0
        ? std::clamp(solvedMeltFraction, 0.02, 0.45)
        : std::clamp(0.16 + mantleAnomalyK / 1800.0, 0.06, 0.30);
    const double mafic = partialMeltSilica(primitiveSilica, meltFraction);
    if (!volcanicArc && !(activeFelsicMeltM3 > 0.0)) return mafic;

    // Rooyakkers et al. (2022), credits/volcanism.md: recharge mixes mafic melt with evolved
    // crustal melt (both active hot felsic melt stock and fertile solid felsic host).
    constexpr double crustalMelt = 0.705;
    const double maficMass = basaltM3 * material::definition::Basalt.density * 0.24;
    const double felsicMass = (volcanicArc ? felsicM3 * 0.14 : 0.0) * material::definition::Granite.density
                            + std::max(0.0, activeFelsicMeltM3) * material::definition::Granite.density;
    const double mass = maficMass + felsicMass;
    return mass > 0.0 ? (maficMass * mafic + felsicMass * crustalMelt) / mass : mafic;
}

material::Material volcanicRock(double silicaMassFraction) {
    // Subalkaline line of the Le Bas et al. (1986) total alkali-silica diagram.
    // The primordial end member is Mg-rich and uses an ultramafic extrusive lithology.
    if (silicaMassFraction < 0.46) return material::Material::Komatiite;
    if (silicaMassFraction < 0.52) return material::Material::Basalt;
    if (silicaMassFraction < 0.57) return material::Material::BasalticAndesite;
    if (silicaMassFraction < 0.63) return material::Material::Andesite;
    if (silicaMassFraction < 0.69) return material::Material::Dacite;
    return material::Material::Rhyolite;
}

} // namespace derivean::sim
