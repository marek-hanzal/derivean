#pragma once

#include "material/type/MaterialIdentifier.hpp"

namespace derivean::simulation::interior {

// Authoritative Slice 4.3 per-cell 3-layer state output (Chemical Crust / Mechanical Lithosphere / Asthenosphere
// plus Airy + thermal isostatic bedrock topography, #95).
struct CrustalIsostasyStepResult {
    double updatedChemicalCrustThicknessMeters = 0.0;
    double updatedChemicalCrustMassKilogramsPerSquareMeter = 0.0;
    double updatedMantleSourceMassDeltaKilogramsPerSquareMeter = 0.0;
    double updatedMantleFelsicMassDeltaKilogramsPerSquareMeter = 0.0;
    double delaminatedRestiteMassKilogramsPerSquareMeter = 0.0;
    double updatedCrustFelsicFraction = 0.0;
    double updatedCrustAgeSeconds = 0.0;
    double updatedLithosphereThicknessMeters = 0.0;
    double updatedCrustBulkDensityKilogramsPerCubicMeter = 3300.0;
    double updatedAsthenosphereLog10ViscosityPascalSeconds = 22.29;
    double updatedDynamicTopographyMeters = 0.0;
    double updatedIsostaticElevationMeters = 0.0;
    double updatedBedrockElevationMeters = 0.0;
    material::MaterialIdentifier resolvedSolidLithology = material::MaterialIdentifier::Peridotite;
};

} // namespace derivean::simulation::interior
