#pragma once

namespace derivean::simulation::columnAtmosphere {

// Transient step volatile fluxes produced by outgassing and subduction recycling before weathering closure.
struct AtmosphereOutgassingStepResult {
    double stepCarbonDioxideSupplyKilograms = 0.0;
    double subductedMantleReturnCarbonDioxideKilograms = 0.0;
    double subductedMantleReturnWaterKilograms = 0.0;
    double subductedMantleReturnNitrogenKilograms = 0.0;
    double volcanicOutgassedSaltKilograms = 0.0;
    double metamorphicDecarbonatedMassKilograms = 0.0;
    double alreadyAppliedSpatialSubductionCarbonateKilograms = 0.0;
    double alreadyAppliedSpatialThermalDecarbonationKilograms = 0.0;
};

} // namespace derivean::simulation::columnAtmosphere
