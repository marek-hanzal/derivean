#pragma once

namespace derivean::simulation::planetColumns {

// Step-level compensated bolide ledger increments shared across momentum, mass, and energy verification passes.
struct BolideStepConservationDeltas {
    double incomingMassKilograms = 0.0;
    double coreAccretedMassKilograms = 0.0;
    double ironAccretedMassKilograms = 0.0;
    double silicateAccretedMassKilograms = 0.0;
    double volatileAccretedMassKilograms = 0.0;
    double escapedMassKilograms = 0.0;
    double atmosphericEscapeMassKilograms = 0.0;
    double escapedLinearMomentumBoundKilogramMetersPerSecond = 0.0;
    double escapedEnergyJoules = 0.0;
    double atmosphericEscapeKineticEnergyJoules = 0.0;
};

} // namespace derivean::simulation::planetColumns
