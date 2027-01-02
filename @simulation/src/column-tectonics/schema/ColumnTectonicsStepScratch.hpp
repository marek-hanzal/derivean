#pragma once

#include "column-tectonics/schema/PlateVelocitySolveOutput.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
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

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t minimumEdgeCapacity) noexcept {
        scratchMemory::borrowPooledVector(slabPullForcesNewtons, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(slabDragStiffnessNewtonsSecondsPerMeter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(previousBrittleDamage, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(subcycleDryElevationMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(velocityOutput.plateVelocity3dMetersPerSecond, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(velocityOutput.edgeNormalVelocityMetersPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(velocityOutput.edgeConvergenceMetersPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(velocityOutput.edgeTectonicStrainRatePerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(velocityOutput.edgePlasticStrainRatePerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(velocityOutput.edgeYieldFraction, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(velocityOutput.edgeRiftOpeningFactor, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(velocityOutput.edgeEffectiveStressPascals, minimumEdgeCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(slabPullForcesNewtons);
        scratchMemory::returnPooledVector(slabDragStiffnessNewtonsSecondsPerMeter);
        scratchMemory::returnPooledVector(previousBrittleDamage);
        scratchMemory::returnPooledVector(subcycleDryElevationMeters);
        scratchMemory::returnPooledVector(velocityOutput.plateVelocity3dMetersPerSecond);
        scratchMemory::returnPooledVector(velocityOutput.edgeNormalVelocityMetersPerSecond);
        scratchMemory::returnPooledVector(velocityOutput.edgeConvergenceMetersPerSecond);
        scratchMemory::returnPooledVector(velocityOutput.edgeTectonicStrainRatePerSecond);
        scratchMemory::returnPooledVector(velocityOutput.edgePlasticStrainRatePerSecond);
        scratchMemory::returnPooledVector(velocityOutput.edgeYieldFraction);
        scratchMemory::returnPooledVector(velocityOutput.edgeRiftOpeningFactor);
        scratchMemory::returnPooledVector(velocityOutput.edgeEffectiveStressPascals);
    }
};

} // namespace derivean::simulation::columnTectonics
