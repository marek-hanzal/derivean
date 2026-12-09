#include "post-impact-lid-bond/fn/EvaluatePostImpactLidBond.hpp"

#include "brittle-bond/fn/EvaluateBrittleBond.hpp"
#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::postImpact {

LidBondReading evaluatePostImpactLidBond(const LidBondReading& previous,
    LidBondGeometry geometry, double tractionPascals, double ageSeconds) {
    if (previous.fractureAgeSeconds) return previous;
    const auto contact = brittleBond::evaluateBrittleBond(tractionPascals,
        silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin,
        geometry.centerSpacingMeters, geometry.centerSpacingMeters * geometry.faceHeightMeters,
        olivineSingleCleavageSurfaceEnergyJoulesPerSquareMeter);
    if (!contact || !contact->broken) return {contact, std::nullopt, ageSeconds, std::nullopt};
    if (!previous.contact) return {contact, ageSeconds, ageSeconds, std::nullopt};

    // Locate the threshold inside the accepted step. Later thermal loading
    // cannot add more elastic energy to a link that already separated.
    const double thresholdStress = contact->normalStressPascals *
        std::sqrt(contact->separationCostJoules / contact->initialElasticEnergyJoules);
    const double previousStress = previous.contact->normalStressPascals;
    const double fraction = std::clamp((thresholdStress - previousStress) /
        (contact->normalStressPascals - previousStress), 0.0, 1.0);
    const double fractureAge = std::lerp(previous.sampleAgeSeconds, ageSeconds, fraction);
    const brittleBond::BrittleBondResponse atFracture{thresholdStress, contact->separationCostJoules, 0.0,
        contact->separationCostJoules, contact->separationCostJoules, 0.0, true};
    return {atFracture, fractureAge, fractureAge, std::nullopt};
}

double measurePostImpactLidBondOpeningMeters(bool fractured,
    LidBondGeometry geometry, double intactTractionPascals) noexcept {
    // At fixed gauge endpoints, releasing a tensile link recovers its axial stretch.
    // Compression closes the faces without restoring the link (see the solid elasticity credits).
    if (!fractured) return 0.0;
    return geometry.centerSpacingMeters * (std::max(0.0, intactTractionPascals) /
        silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin);
}

} // namespace derivean::simulation::postImpact
