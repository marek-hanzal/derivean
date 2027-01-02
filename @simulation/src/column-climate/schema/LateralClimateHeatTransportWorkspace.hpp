#pragma once

#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cstddef>
#include <vector>

namespace derivean::simulation::columnClimate {

// Reusable solver scratch and warm-start potential temperature carried across consecutive thermal substeps.
struct LateralClimateHeatTransportWorkspace {
    SparseVoronoiLinearSystem newtonSystem{};
    SparseVoronoiSolverWorkspace solverWorkspace{};
    SparseVoronoiMultigridHierarchy multigridHierarchy{};
    std::vector<double> warmStartPotentialTemperatureKelvin{};
    std::vector<double> baseTransportDiagonal{};
    std::vector<double> newtonStepKelvin{};
    std::vector<double> atmosphericEdgeFluxWatts{};
    std::vector<double> oceanEdgeFluxWatts{};
    std::vector<double> upwellingHeatFlux{};
    std::vector<double> upwellingDamping{};

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t minimumEdgeCapacity) noexcept {
        scratchMemory::borrowPooledVector(newtonSystem.diagonalWeights, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(newtonSystem.rightHandSide, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(baseTransportDiagonal, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(newtonStepKelvin, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(atmosphericEdgeFluxWatts, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(oceanEdgeFluxWatts, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(upwellingHeatFlux, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(upwellingDamping, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(newtonSystem.diagonalWeights);
        scratchMemory::returnPooledVector(newtonSystem.rightHandSide);
        scratchMemory::returnPooledVector(baseTransportDiagonal);
        scratchMemory::returnPooledVector(newtonStepKelvin);
        scratchMemory::returnPooledVector(atmosphericEdgeFluxWatts);
        scratchMemory::returnPooledVector(oceanEdgeFluxWatts);
        scratchMemory::returnPooledVector(upwellingHeatFlux);
        scratchMemory::returnPooledVector(upwellingDamping);
    }
};

} // namespace derivean::simulation::columnClimate
