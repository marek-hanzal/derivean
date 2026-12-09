#include "post-impact-lid-bond/fn/EvaluatePostImpactLidBond.hpp"

#include "brittle-bond/fn/EvaluateBrittleBond.hpp"
#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"
#include "post-impact-lid-stress/fn/MeasurePostImpactLidStress.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::postImpact {

LidBondReading evaluatePostImpactLidBond(const LidBondReading& previous,
    LidBondGeometry geometry, std::span<const mixtureRadialCooling::MixtureCoolingShell> shells,
    double surfaceTemperatureKelvin, double ageSeconds) {
    if (previous.fractureAgeSeconds) return previous;
    const double solidDepthMeters = measurePostImpactSolidDepthMeters(shells, surfaceTemperatureKelvin);
    if (solidDepthMeters < geometry.faceHeightMeters) return {};
    const double tractionPascals = measurePostImpactSurfaceLayerStressPascals(
        shells, surfaceTemperatureKelvin, solidDepthMeters, geometry.faceHeightMeters);
    const auto contact = brittleBond::evaluateBrittleBond(tractionPascals,
        silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin,
        geometry.centerSpacingMeters, geometry.centerSpacingMeters * geometry.faceHeightMeters,
        olivineSingleCleavageSurfaceEnergyJoulesPerSquareMeter);
    if (!contact || !contact->broken) return {contact, std::nullopt, ageSeconds};
    if (!previous.contact) return {contact, ageSeconds, ageSeconds};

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
    return {atFracture, fractureAge, fractureAge};
}

} // namespace derivean::simulation::postImpact
