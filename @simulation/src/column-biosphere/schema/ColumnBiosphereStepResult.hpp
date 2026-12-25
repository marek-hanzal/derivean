#pragma once

namespace derivean::simulation::columnBiosphere {

// Substep tectonic and weathering forcing passed from AdvancePlanetColumns into global biosphere biogeochemistry.
struct BiosphereStepForcing {
    double volcanicMagmaMassKilograms = 0.0;
    double subductedBasaltRecycledKilograms = 0.0;
    double weatheredCarbonDioxideMassKilograms = 0.0;
};

// Step-level biogeochemical redox transfer diagnostics emitted by evolveColumnBiosphere.
struct ColumnBiosphereStepSummary {
    double habitableSunlitOceanFraction = 0.0;
    double subaerialLandFraction = 0.0;
    double buriedOrganicCarbonMassKilograms = 0.0;
    double marineOxygenProducedMassKilograms = 0.0;
    double volcanicAndCrustalOxygenTitratedMassKilograms = 0.0;
    double oxidativeWeatheringCarbonMassKilograms = 0.0;
    double subductedRedoxCarbonDioxideMassKilograms = 0.0;
};

} // namespace derivean::simulation::columnBiosphere
