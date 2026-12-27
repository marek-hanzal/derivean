#pragma once

namespace derivean::simulation::columnAtmosphere {

// Step-level volatile transfer diagnostics emitted by evolveColumnAtmosphere for inspection and verification.
struct ColumnAtmosphereStepSummary {
    double magmaOceanDegassedWaterMassKilograms = 0.0;
    double magmaOceanDegassedCarbonDioxideMassKilograms = 0.0;
    double magmaOceanDegassedNitrogenMassKilograms = 0.0;
    double volcanicOutgassedWaterMassKilograms = 0.0;
    double volcanicOutgassedCarbonDioxideMassKilograms = 0.0;
    double volcanicOutgassedNitrogenMassKilograms = 0.0;
    double weatheredCarbonDioxideMassKilograms = 0.0;
    double subductedCarbonateRecycledMassKilograms = 0.0;
    double subductedWaterRegassedMassKilograms = 0.0;
    double subductedNitrogenRegassedMassKilograms = 0.0;
    double thermallyDecarbonatedMassKilograms = 0.0;
    double condensedWaterMassChangeKilograms = 0.0;
    double condensedSilicateRainMassKilograms = 0.0;
    double vaporizedSilicateMassKilograms = 0.0;
    double spaceEscapedMassKilograms = 0.0;
};

} // namespace derivean::simulation::columnAtmosphere
