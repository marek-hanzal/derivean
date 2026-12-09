#pragma once

#include "shear-fracture/schema/ShearFractureReading.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::shearFracture {

// Work and stiffness refer to one unit of contact area. Load is fixed during the slip update.
[[nodiscard]] inline ShearFractureReading advanceShearFracture(ShearFractureReading previous,
    double imposedOffsetMeters, double stiffnessPascalsPerMeter, double frictionStressPascals,
    double separationWorkJoulesPerSquareMeter, double ageSeconds) noexcept {
    const double trialStress = stiffnessPascalsPerMeter * (imposedOffsetMeters - previous.slipMeters);
    const double remainingStress = std::clamp(trialStress, -frictionStressPascals, frictionStressPascals);
    const double slipIncrement = (trialStress - remainingStress) / stiffnessPascalsPerMeter;
    const double releaseAfterFriction = 0.5 * stiffnessPascalsPerMeter * slipIncrement * slipIncrement;
    const bool fractures = !previous.fractureAgeSeconds && slipIncrement != 0.0 &&
        releaseAfterFriction >= separationWorkJoulesPerSquareMeter;
    if (fractures) {
        previous.fractureAgeSeconds = ageSeconds;
        previous.fractureWorkJoulesPerSquareMeter = separationWorkJoulesPerSquareMeter;
    }

    if (previous.fractureAgeSeconds) {
        previous.slipMeters += slipIncrement;
        // The interface resists slip at the friction stress. A quasistatic step leaves the remaining
        // relaxation energy in the mechanical ledger instead of adding it to the thermal solver.
        previous.frictionHeatJoulesPerSquareMeter += std::abs(slipIncrement * remainingStress);
        previous.releasedMechanicalEnergyJoulesPerSquareMeter += releaseAfterFriction -
            (fractures ? separationWorkJoulesPerSquareMeter : 0.0);
        previous.elasticShearStressPascals = remainingStress;
    } else {
        previous.elasticShearStressPascals = trialStress;
    }
    const double stress = previous.elasticShearStressPascals;
    previous.elasticEnergyJoulesPerSquareMeter = 0.5 * stress * stress / stiffnessPascalsPerMeter;
    return previous;
}

} // namespace derivean::simulation::shearFracture
