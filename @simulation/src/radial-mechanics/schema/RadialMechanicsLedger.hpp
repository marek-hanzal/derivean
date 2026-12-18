#pragma once

#include <cstdint>

namespace derivean::simulation::radialMechanics {

// Conservation and physical observable ledger emitted for every radial mechanics step.
struct RadialMechanicsLedger {
    double gravitationalSettlingHeatingJoules = 0.0;
    double pressureVolumeWorkJoules = 0.0;
    double mechanicalCompressionWorkJoules = 0.0;
    double gravitationalBindingEnergyBeforeJoules = 0.0;
    double gravitationalBindingEnergyAfterJoules = 0.0;
    double gravitationalBindingEnergyChangeJoules = 0.0;
    double advectionEnergyResidualJoules = 0.0;
    double netInternalEnergyChangeJoules = 0.0;
    double balanceResidualJoules = 0.0;
    double totalSettledMassKilograms = 0.0;
    double maximumSpeciesMassRelativeError = 0.0;
    double meanSurfaceRadiusBeforeMeters = 0.0;
    double meanSurfaceRadiusAfterMeters = 0.0;
    double maximumSurfaceDisplacementMeters = 0.0;
    std::uint32_t settlingSubstepCount = 0U;
    std::uint32_t hydrostaticIterations = 0U;
    std::uint64_t pressureCeilingClampCount = 0U;
    std::uint64_t gravityFloorClampCount = 0U;
    std::uint64_t adiabaticEnergyFloorClampCount = 0U;
};

} // namespace derivean::simulation::radialMechanics
