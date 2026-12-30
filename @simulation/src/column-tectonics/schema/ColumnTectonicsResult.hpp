#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

struct ColumnTectonicsStepSummary {
    double maximumPlateSpeedMetersPerSecond = 0.0;
    double maximumSlabPullLoadKilogramsPerSquareMeter = 0.0;
    double ridgeBasaltEmplacedKilograms = 0.0;
    double decompressionMeltEmplacedKilograms = 0.0;
    double subductedBasaltRecycledKilograms = 0.0;
    double locallyRecycledCarbonateCarbonDioxideKilograms = 0.0;
    double locallyRecycledPoreFluidMassKilograms = 0.0;
    double arcFelsicProducedKilograms = 0.0;
    double archeanTtgFelsicProducedKilograms = 0.0;
    double segregatedCoreIronMassKilograms = 0.0;
    double maximumTectonicStressPascals = 0.0;
    double maximumTensileStressPascals = 0.0;
    double maximumEdgeDamage = 0.0;
    double maximumStrainRatePerSecond = 0.0;
    std::uint32_t velocitySolverIterations = 0U;
    std::uint32_t picardIterations = 0U;
    std::uint32_t velocitySolveCount = 0U;
    std::uint32_t advectionSubsteps = 0U;
    std::uint32_t newlyFracturedEdgeCount = 0U;
    std::uint32_t activeDamagedEdgeCount = 0U;
};

} // namespace derivean::simulation::columnTectonics
