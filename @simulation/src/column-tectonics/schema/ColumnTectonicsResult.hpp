#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

struct ColumnTectonicsStepSummary {
    double maximumPlateSpeedMetersPerSecond = 0.0;
    double maximumSlabPullLoadKilogramsPerSquareMeter = 0.0;
    double ridgeBasaltEmplacedKilograms = 0.0;
    double subductedBasaltRecycledKilograms = 0.0;
    double arcFelsicProducedKilograms = 0.0;
    std::uint32_t velocitySolverIterations = 0U;
    std::uint32_t advectionSubsteps = 0U;
};

} // namespace derivean::simulation::columnTectonics
