#pragma once

namespace derivean::simulation::columnAtmosphere {

// Mechanical, thermal, and mass accounting output returned by impact atmospheric erosion so bolide kinetic-energy
// partition and linear/angular momentum closure remain exact to machine precision.
struct ImpactAtmosphericErosionResult {
    double erodedMassKilograms = 0.0;
    double removedThermalEnthalpyJoules = 0.0;
    double mechanicalEscapeWorkJoules = 0.0;
    double escapedLinearMomentumMagnitudeKilogramMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::columnAtmosphere
