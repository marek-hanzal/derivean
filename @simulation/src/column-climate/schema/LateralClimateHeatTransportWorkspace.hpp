#pragma once

#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"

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
};

} // namespace derivean::simulation::columnClimate
