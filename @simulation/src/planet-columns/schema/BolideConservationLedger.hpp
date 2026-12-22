#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::simulation::planetColumns {

// Cumulative external bolide mass, kinetic-energy partition, enthalpy, and linear/angular momentum conservation ledger.
struct BolideConservationLedger {
    double incomingMassKilograms = 0.0;
    double coreAccretedMassKilograms = 0.0;
    double ironAccretedMassKilograms = 0.0;
    double silicateAccretedMassKilograms = 0.0;
    double volatileAccretedMassKilograms = 0.0;
    double escapedMassKilograms = 0.0;
    double atmosphericEscapeMassKilograms = 0.0;

    double incomingEnthalpyJoules = 0.0;
    double atmosphericHeatingEnergyJoules = 0.0;
    double shockThermalEnergyJoules = 0.0;
    double seismicEnergyJoules = 0.0;
    double ejectaWorkEnergyJoules = 0.0;
    double escapedEnergyJoules = 0.0;
    double atmosphericEscapeKineticEnergyJoules = 0.0;
    double deliveredKineticEnergyJoules = 0.0;

    core::Vector3Double incomingLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double deliveredLinearMomentumKilogramMetersPerSecond{};
    core::Vector3Double escapedLinearMomentumKilogramMetersPerSecond{};
    double escapedLinearMomentumBoundKilogramMetersPerSecond = 0.0;
    core::Vector3Double incomingAngularMomentumKilogramMetersSquaredPerSecond{};
    core::Vector3Double deliveredAngularMomentumKilogramMetersSquaredPerSecond{};
    core::Vector3Double escapedAngularMomentumKilogramMetersSquaredPerSecond{};
};

} // namespace derivean::simulation::planetColumns
