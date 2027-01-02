#pragma once

#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstddef>
#include <vector>

namespace derivean::simulation::columnMantle {

struct MantleEvolutionScratch {
    std::vector<double> chunkWeightedTemperature;
    std::vector<double> chunkSolidAngle;
    std::vector<double> temperatureAnomalyKelvin;
    std::vector<core::Vector3Double> mantleVelocityVectors;
    std::vector<double> chunkMaximumVelocity;
    std::vector<double> chunkMaximumTraction;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(temperatureAnomalyKelvin, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(mantleVelocityVectors, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(temperatureAnomalyKelvin);
        scratchMemory::returnPooledVector(mantleVelocityVectors);
    }
};

} // namespace derivean::simulation::columnMantle
