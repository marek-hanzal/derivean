#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnImpacts {

// Reusable caller-thread double-buffered workspace for parallel RK2 semi-Lagrangian impact catalog advection.
struct ColumnImpactAdvectionWorkspace {
    std::vector<core::Vector3Double> cellPlateVelocityVectors;
    std::vector<std::uint8_t> chunkHasMotion;
    std::vector<std::uint32_t> priorGenerationIdentifier;
    std::vector<float> priorFluence;
    std::vector<float> priorBurial;
    std::vector<float> priorDegradation;
    std::vector<crustalImpacts::CellImpactHistoryTrack> priorTracks;
    std::vector<std::array<float, crustalImpacts::mesoscaleBandCount>> priorBandFluence;
    std::vector<std::array<crustalImpacts::CellImpactHistoryTrack, crustalImpacts::mesoscaleBandCount>> priorBandTracks;
    std::vector<float> priorOriginX;
    std::vector<float> priorOriginY;
    std::vector<float> priorOriginZ;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(cellPlateVelocityVectors, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(cellPlateVelocityVectors);
    }
};

} // namespace derivean::simulation::columnImpacts
