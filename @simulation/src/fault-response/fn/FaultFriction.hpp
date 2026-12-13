#pragma once

#include "fault-response/fn/FaultTrial.hpp"
#include "fault-response/schema/FaultResponseStep.hpp"

namespace derivean::simulation::planet::fault {

// Potyondy & Cundall (2004), section 2.3, equations 4-11 and contact
// bonds, per unit area. Adopt only the room-temperature slope of Bakker
// et al. (2019), section 3.2, equation 1 (docs/credits.md). A broken bond
// has zero cohesion. The silicate shear limit also bounds friction.
[[nodiscard]] inline double frictionPascals(const FaultResponse& response, const FaultLoading& loading) noexcept {
    constexpr double frictionCoefficient = 0.704;
    const double modulus = normalModulusPascals(loading.strength);
    const double compression = loading.confinementPascals / modulus - response.elasticNormalStrain;
    return frictionCoefficient * (modulus * std::max(0., compression));
}

inline void projectShear(FaultResponseStep& step, const FaultLoading& loading, double limitPascals,
                         double averagePascals, double slipMultiplier) noexcept {
    auto& response = step.response;
    const double magnitude = shearStrain(response);
    const double retained = limitPascals / loading.strength.shearModulusPascals;
    const double slip = (magnitude - retained) * loading.sampleLengthMeters * slipMultiplier;
    // Undo the strain conversion to recover the actual jump. Work uses
    // the projection of that jump onto the common shear traction direction.
    const auto strike = response.elasticStrikeStrain / magnitude;
    const auto vertical = response.elasticVerticalStrain / magnitude;
    const auto projectedDistance = slip * (strike * strike / loading.strikeShearFactor + vertical * vertical);
    step.releasedEnergyJoulesPerSquareMeter += averagePascals * projectedDistance;
    response.strikeSlipMeters += (slip * strike) / loading.strikeShearFactor;
    response.verticalSlipMeters += slip * vertical;
    response.elasticStrikeStrain *= retained / magnitude;
    response.elasticVerticalStrain *= retained / magnitude;
}

// Instantaneous unloading after rupture or change of pressure. Integrate
// the linear spring traction over the released part of the displacement.
inline void unloadContact(FaultResponseStep& step, const FaultLoading& loading) noexcept {
    auto& response = step.response;
    const double modulus = normalModulusPascals(loading.strength);
    const double extension = response.elasticNormalStrain - loading.confinementPascals / modulus;
    const double limit = std::min(loading.strength.shearStrengthPascals, frictionPascals(response, loading));
    if (extension > 0.) {
        response.openingMeters = loading.sampleLengthMeters * extension;
        step.releasedEnergyJoulesPerSquareMeter += 0.5 * modulus * extension * response.openingMeters;
        response.elasticNormalStrain = 0.;
    }
    const double shear = loading.strength.shearModulusPascals * shearStrain(response);
    if (shear > limit) {
        projectShear(step, loading, limit, 0.5 * (shear + limit), 1.);
    }
}

// Stop sticking at the first intersection with either the friction cone
// or the silicate limit. The admissible normal compression varies linearly
// along the Maxwell strain segment until the walls lose contact.
inline void slideContact(FaultResponseStep& step, const FaultResponse& trial, const FaultLoading& loading,
                         double elapsed) noexcept {
    const auto& strength = loading.strength;
    const double modulus = strength.shearModulusPascals;
    const double shear = modulus * shearStrain(trial);
    const double friction = frictionPascals(trial, loading);
    const double limit = std::min(strength.shearStrengthPascals, friction);
    const auto previous = step.response;
    step.response = trial;
    if (shear <= limit) {
        return;
    }

    const double initialFriction = frictionPascals(previous, loading);
    const double rockLimit = strength.shearStrengthPascals / modulus;
    const double rockExit =
        shear > strength.shearStrengthPascals ? shearExitFraction(previous, trial, rockLimit, rockLimit) : 1.;
    const double frictionExit =
        shear > friction ? shearExitFraction(previous, trial, initialFriction / modulus, friction / modulus) : 1.;
    const double first = std::min(rockExit, frictionExit);
    const double startLimit = std::min(strength.shearStrengthPascals, std::lerp(initialFriction, friction, first));

    // Invert the Maxwell ramp on the sliding part alone. Constant slip
    // rate along the final trial shear and mean endpoint friction are exact
    // for steady clamping and proportional shear, approximate otherwise.
    const double sliding = elapsed * (1. - elapsedFraction(first, elapsed));
    const double multiplier = sliding > 0. ? sliding / -std::expm1(-sliding) : 1.;
    projectShear(step, loading, limit, 0.5 * (startLimit + limit), multiplier);
}

} // namespace derivean::simulation::planet::fault
