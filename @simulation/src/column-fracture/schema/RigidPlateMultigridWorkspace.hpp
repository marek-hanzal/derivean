#pragma once

#include "column-fracture/schema/TangentVector2D.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture {

// Preallocated zero-allocation scratch storage for 3-DOF rigid-body algebraic multigrid K-cycles and FPCG(1).
struct RigidPlateMultigridWorkspace {
    static constexpr std::size_t flexibleKrylovHistoryCapacity = 1U;
    static constexpr std::size_t flexibleKrylovRingCapacity = flexibleKrylovHistoryCapacity + 1U;

    std::vector<TangentVector2D> fineSmoothedSolution;
    std::vector<std::vector<double>> levelRightHandSides;
    std::vector<std::vector<double>> levelSolutions;
    std::vector<std::vector<double>> levelSmootherScratch;
    std::vector<std::vector<double>> levelKrylovPrimaryDirection;
    std::vector<std::vector<double>> levelKrylovPrimaryAction;
    std::vector<std::vector<double>> levelKrylovResidual;
    std::vector<std::vector<double>> levelKrylovSecondaryDirection;
    std::vector<std::vector<double>> levelKrylovSecondaryAction;
    std::vector<double> buildCellMaximumStiffness;
    std::vector<double> coarsestLowerTriangleScratch;
    std::array<std::vector<TangentVector2D>, flexibleKrylovRingCapacity> flexibleDirections;
    std::array<std::vector<TangentVector2D>, flexibleKrylovRingCapacity> flexibleActions;
    std::vector<double> chunkProjectionScratch;
};

} // namespace derivean::simulation::columnFracture
