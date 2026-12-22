#pragma once

#include <vector>

namespace derivean::simulation::sphericalMultigrid {

// Workspace buffers for damped matrix-free Newton-CG optimization of the strictly convex Sinkhorn (1964) dual.
struct SinkhornDualWorkspace {
    std::vector<double> targetColumnSolidAngles;
    std::vector<double> columnLogPotentials;
    std::vector<double> candidatePotentials;
    std::vector<double> mantleColumnScales;
    std::vector<double> surfaceRowNormalizers;
    std::vector<double> normalizedSupportWeights;
    std::vector<double> currentColumnSolidAngles;
    std::vector<double> dualGradient;
    std::vector<double> hessianDiagonal;
    std::vector<double> inverseHessianDiagonal;
    std::vector<double> newtonStep;
    std::vector<double> conjugateResidual;
    std::vector<double> preconditionedResidual;
    std::vector<double> searchDirection;
    std::vector<double> hessianAction;
    std::vector<double> surfaceMeanSearchDirection;
};

} // namespace derivean::simulation::sphericalMultigrid
