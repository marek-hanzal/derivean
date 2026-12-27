#pragma once

#include "column-tectonics/schema/PlateVelocitySolveOutput.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct ColumnTectonicsStepScratch {
    std::vector<core::Vector3Double> slabPullForcesNewtons;
    std::vector<double> slabDragStiffnessNewtonsSecondsPerMeter;
    PlateVelocitySolveOutput velocityOutput;
    std::vector<double> chunkMaximumStress;
    std::vector<double> chunkMaximumStrainRate;
    std::vector<double> previousBrittleDamage;
    std::vector<std::uint32_t> chunkNewlyFractured;
    std::vector<std::uint32_t> chunkActiveDamaged;
    std::vector<double> chunkMaximumDamage;
    std::vector<double> subcycleDryElevationMeters;
};

} // namespace derivean::simulation::columnTectonics
