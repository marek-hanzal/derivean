#pragma once

namespace derivean::simulation::columnHydrosphere {
struct HydrosphereErosionClimateContext;
} // namespace derivean::simulation::columnHydrosphere

namespace derivean::simulation::columnBiosphere {

// Substep tectonic, weathering, and hydrologic climate forcing passed into biosphere biogeochemistry and flora.
struct BiosphereStepForcing {
    double volcanicMagmaMassKilograms = 0.0;
    double subductedBasaltRecycledKilograms = 0.0;
    double weatheredCarbonDioxideMassKilograms = 0.0;
    const columnHydrosphere::HydrosphereErosionClimateContext* climateContext = nullptr;
};

// Step-level biogeochemical redox and terrestrial biosphere diagnostics emitted by evolveColumnBiosphere.
struct ColumnBiosphereStepSummary {
    double habitableSunlitOceanFraction = 0.0;
    double subaerialLandFraction = 0.0;
    double buriedOrganicCarbonMassKilograms = 0.0;
    double terrestrialBuriedOrganicCarbonMassKilograms = 0.0;
    double marineOxygenProducedMassKilograms = 0.0;
    double volcanicAndCrustalOxygenTitratedMassKilograms = 0.0;
    double oxidativeWeatheringCarbonMassKilograms = 0.0;
    double subductedRedoxCarbonDioxideMassKilograms = 0.0;
    double meanLandSoilThicknessMeters = 0.0;
    double meanLandBiomassCarbonDensityKilogramsPerSquareMeter = 0.0;
    double vegetatedLandFraction = 0.0;
};

} // namespace derivean::simulation::columnBiosphere
