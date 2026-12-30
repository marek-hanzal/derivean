#pragma once

#include "spherical-multigrid/schema/ScalarMultigridOperator.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::simulation::columnFlexure {

struct SphericalFlexureWorkspace {
    std::vector<double> bendingWeightNewtonsPerMeter; // D_i / A_i [N/m]
    std::vector<double> foundationStiffnessNewtonsPerMeter;
    std::vector<double> inverseDiagonal;
    std::vector<double> residual;
    std::vector<double> preconditioned;
    std::vector<double> search;
    std::vector<double> bendingMoment;
    std::vector<double> action;
    std::vector<double> chunkPrimarySums;
    std::vector<double> chunkSecondarySums;

    // Cached variable-coefficient factored screened-Helmholtz preconditioner H = diag(sqrt(f_i)) + L_tilde(sqrt(c)).
    std::vector<double> helmholtzSquareRootFoundation;
    std::vector<double> helmholtzSquareRootBending;
    std::vector<double> helmholtzDiagonal;
    std::vector<double> helmholtzConductances;
    std::vector<double> helmholtzIntermediate;
    std::optional<sphericalMultigrid::ScalarMultigridHierarchy> helmholtzHierarchy;
    sphericalMultigrid::ScalarMultigridWorkspace helmholtzWorkspace;
    const void* cachedGridPointer = nullptr;
    std::uint32_t cachedCellCount = 0U;

    void resize(std::uint32_t cellCount, std::size_t chunkCount) {
        if (bendingWeightNewtonsPerMeter.size() != cellCount) {
            bendingWeightNewtonsPerMeter.resize(cellCount);
            foundationStiffnessNewtonsPerMeter.resize(cellCount);
            inverseDiagonal.resize(cellCount);
            residual.resize(cellCount);
            preconditioned.resize(cellCount);
            search.resize(cellCount);
            bendingMoment.resize(cellCount);
            action.resize(cellCount);
        }
        if (chunkPrimarySums.size() != chunkCount) {
            chunkPrimarySums.resize(chunkCount);
            chunkSecondarySums.resize(chunkCount);
        }
    }
};

} // namespace derivean::simulation::columnFlexure
