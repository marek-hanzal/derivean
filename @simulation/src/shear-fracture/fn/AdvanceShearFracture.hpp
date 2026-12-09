#pragma once

#include "shear-fracture/schema/ShearFractureReading.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::shearFracture {

// Work and stiffness refer to one unit of contact area. For an open bond, apply a changed
// friction limit at the old offset, then drive quasistatically at that limit.
[[nodiscard]] inline ShearFractureReading advanceShearFracture(ShearFractureReading previous,
    double imposedOffsetMeters, double stiffnessPascalsPerMeter, double frictionStressPascals,
    double separationWorkJoulesPerSquareMeter, double ageSeconds) noexcept {
    if (previous.fractureAgeSeconds) {
        const double stress = previous.elasticShearStressPascals;
        const double retainedStress = std::clamp(stress, -frictionStressPascals, frictionStressPascals);
        const double unloadingSlip = (stress - retainedStress) / stiffnessPascalsPerMeter;
        previous.slipMeters += unloadingSlip;
        previous.frictionHeatJoulesPerSquareMeter += std::abs(unloadingSlip * retainedStress);
        previous.releasedMechanicalEnergyJoulesPerSquareMeter +=
            0.5 * stiffnessPascalsPerMeter * unloadingSlip * unloadingSlip;
    }

    const double trialStress = stiffnessPascalsPerMeter * (imposedOffsetMeters - previous.slipMeters);
    const double remainingStress = std::clamp(trialStress, -frictionStressPascals, frictionStressPascals);
    const double slipIncrement = (trialStress - remainingStress) / stiffnessPascalsPerMeter;
    if (!previous.fractureAgeSeconds && slipIncrement != 0.0) {
        const double releaseAfterFriction = 0.5 * stiffnessPascalsPerMeter * slipIncrement * slipIncrement;
        if (releaseAfterFriction >= separationWorkJoulesPerSquareMeter) {
            previous.fractureAgeSeconds = ageSeconds;
            previous.fractureWorkJoulesPerSquareMeter = separationWorkJoulesPerSquareMeter;
            previous.releasedMechanicalEnergyJoulesPerSquareMeter +=
                releaseAfterFriction - separationWorkJoulesPerSquareMeter;
        }
    }

    if (previous.fractureAgeSeconds) {
        previous.slipMeters += slipIncrement;
        // The elastic predictor overshoot is not stored energy on an already sliding interface.
        previous.frictionHeatJoulesPerSquareMeter += std::abs(slipIncrement * remainingStress);
        previous.elasticShearStressPascals = remainingStress;
    } else {
        previous.elasticShearStressPascals = trialStress;
    }
    const double stress = previous.elasticShearStressPascals;
    previous.elasticEnergyJoulesPerSquareMeter = 0.5 * stress * stress / stiffnessPascalsPerMeter;
    return previous;
}

} // namespace derivean::simulation::shearFracture
