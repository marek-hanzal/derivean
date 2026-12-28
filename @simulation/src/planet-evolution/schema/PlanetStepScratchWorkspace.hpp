#pragma once

#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "column-impacts/schema/NewlyCreatedMacroCraters.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "planet-evolution/fn/AdvanceSubstepSurfaceEvolution.hpp"
#include "planet-evolution/schema/QuasiStaticBedrockSnapshot.hpp"

#include <vector>

namespace derivean::simulation::planetEvolution::detail {

// Reusable thread-local scratch workspace hoisted across advancePlanetColumns substeps and steps to preserve all
// substep vector capacities while explicitly clearing every flag and size before each substep (0-ULP bit-identical).
struct PlanetStepScratchWorkspace {
    QuasiStaticBedrockSnapshot bedrockSnapshot{};
    columnClimate::StepClimateTransferCache stepClimateCache{};
    std::vector<double> priorStepFlexuralDeflectionMeters{};
    columnTectonics::ColumnSurfaceResurfacingOutput surfaceResurfacing{};
    columnImpacts::NewlyCreatedMacroCraters newlyCreatedMacroCraters{};
    columnHydrosphere::HydrosphereErosionClimateContext erosionClimateContext{};
    SubstepSurfaceEvolutionOutput surfaceEvolutionOutput{};
};

} // namespace derivean::simulation::planetEvolution::detail
