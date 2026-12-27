#pragma once

namespace derivean::simulation::columnAtmosphere {

// Transient step carbon dioxide fluxes produced by outgassing and subduction recycling before weathering closure.
struct AtmosphereOutgassingStepResult {
    double stepCarbonDioxideSupplyKilograms = 0.0;
    double subductedMantleReturnCarbonDioxideKilograms = 0.0;
    double metamorphicDecarbonatedMassKilograms = 0.0;
};

} // namespace derivean::simulation::columnAtmosphere
