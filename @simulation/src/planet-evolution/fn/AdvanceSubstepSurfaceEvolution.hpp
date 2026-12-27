#pragma once

#include "column-atmosphere/schema/VolcanicAtmosphereForcing.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-erosion/schema/ColumnErosionSurfaceResurfacingOutput.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-evolution/schema/PlanetStepInputs.hpp"
#include "planet-evolution/schema/PlanetStepResult.hpp"
#include "planet-evolution/schema/QuasiStaticBedrockSnapshot.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::planetEvolution::detail {

struct SubstepSurfaceEvolutionOutput {
    std::vector<double> substepOceanBasalHeatFlux;
    columnErosion::ColumnErosionSurfaceResurfacingOutput erosionResurfacing;
    std::vector<float> cellStepAeolianCraterExposure;
    double aeolianCraterDiffusivitySquareMetersPerSecond = 0.0;
    double surfaceTransportedCrustMassKilograms = 0.0;
};

// Executes the coupled atmosphere, hydrosphere, global biosphere redox, fluvial/coastal/glacial erosion, and aeolian
// surface transport sub-pipeline in exact physical operator order.
[[nodiscard]] std::expected<SubstepSurfaceEvolutionOutput, std::string> advanceSubstepSurfaceEvolution(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& substepInterval,
    const columnAtmosphere::VolcanicAtmosphereForcing& volcanicForcing, const PlanetStepInputs& inputs,
    PlanetStepResult& resultInOut, columnClimate::StepClimateTransferCache* stepClimateCache = nullptr,
    const QuasiStaticBedrockSnapshot* quasiStaticBedrock = nullptr, double quasiStaticBedrockRetentionFactor = 0.0);

} // namespace derivean::simulation::planetEvolution::detail
