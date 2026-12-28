#pragma once

#include "mesoscale-incision/schema/SeepageFaceDischarge.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::mesoscaleIncision {

// Quasi-steady perched/phreatic subsurface fluid table and global finite-volume fluid mass balance ledger.
struct SubsurfaceFluidTable {
    std::uint32_t gridSide = 0U;
    std::vector<double> hydraulicHeadMeters;
    std::vector<double> saturatedThicknessMeters;
    std::vector<double> rechargeInputCubicMetersPerSecond;
    std::vector<double> boundaryOutflowCubicMetersPerSecond;
    std::vector<SeepageFaceDischarge> seepageFaces;

    double totalRechargeCubicMetersPerSecond = 0.0;
    double totalSeepageCubicMetersPerSecond = 0.0;
    double totalBoundaryOutflowCubicMetersPerSecond = 0.0;
    double maximumNodeResidualCubicMetersPerSecond = 0.0;
    double relativeMassBalanceError = 0.0;
    std::uint32_t convergedOuterIterations = 0U;
};

} // namespace derivean::engine::mesoscaleIncision
