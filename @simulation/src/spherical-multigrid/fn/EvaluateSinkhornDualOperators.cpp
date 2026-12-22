#include "spherical-multigrid/fn/SphericalHierarchyBuilderInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::sphericalMultigrid::detail {

void subtractVectorMean(std::vector<double>& values) noexcept {
    if (values.empty()) {
        return;
    }
    world::CompensatedSum sum{};
    for (const double value : values) {
        world::accumulate(sum, value);
    }
    const double meanValue = world::combined(sum) / static_cast<double>(values.size());
    for (double& value : values) {
        value -= meanValue;
    }
}

double computeCompensatedInnerProduct(const std::vector<double>& first, const std::vector<double>& second) noexcept {
    world::CompensatedSum sum{};
    for (std::size_t index = 0U; index < first.size(); ++index) {
        world::accumulate(sum, first[index] * second[index]);
    }
    return world::combined(sum);
}

// Evaluates the strictly convex Sinkhorn (1964) dual objective F(u) = sum_s Omega_s log(Z_s(u)) - sum_c
// Omega_target(c) u_c, exact row-stochastic weights w_tilde(s, c), and exact gradient g_c = A_c(u) - target_c.
void evaluateSinkhornDualState(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                               const MantleToSurfaceGridMapping& mapping, const std::vector<double>& potentials,
                               SinkhornDualWorkspace& workspace, double& dualObjectiveOutput,
                               double& maximumRelativeColumnErrorOutput, bool storeNormalizedWeights) noexcept {
    const std::uint32_t mantleColumnCount = mapping.mantleColumnCount;
    const std::uint32_t surfaceCellCount = mapping.surfaceCellCount;

    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        workspace.mantleColumnScales[column] = std::exp(potentials[column]);
    }
    std::ranges::fill(workspace.surfaceRowNormalizers, 0.0);
    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        const std::uint32_t supportBegin = mapping.barycentricSupportOffsetsByMantleColumn[column];
        const std::uint32_t supportEnd = mapping.barycentricSupportOffsetsByMantleColumn[column + 1U];
        const double columnScale = workspace.mantleColumnScales[column];
        for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
            const std::uint32_t surfaceCell = mapping.barycentricSupportCellsByMantleColumn[supportSlot];
            workspace.surfaceRowNormalizers[surfaceCell] +=
                mapping.barycentricSupportWeightsByMantleColumn[supportSlot] * columnScale;
        }
    }
    world::CompensatedSum objectiveSum{};
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceCellCount; ++surfaceCell) {
        const double normalizer = workspace.surfaceRowNormalizers[surfaceCell];
        if (normalizer > 0.0) {
            world::accumulate(objectiveSum, surfaceGrid.cellSolidAnglesSteradians[surfaceCell] * std::log(normalizer));
        }
    }
    double maximumRelativeError = 0.0;
    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        const std::uint32_t supportBegin = mapping.barycentricSupportOffsetsByMantleColumn[column];
        const std::uint32_t supportEnd = mapping.barycentricSupportOffsetsByMantleColumn[column + 1U];
        const double columnScale = workspace.mantleColumnScales[column];
        world::CompensatedSum columnSolidAngleSum{};
        for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
            const std::uint32_t surfaceCell = mapping.barycentricSupportCellsByMantleColumn[supportSlot];
            const double normalizer = workspace.surfaceRowNormalizers[surfaceCell];
            const double normalizedWeight =
                normalizer > 0.0
                    ? ((mapping.barycentricSupportWeightsByMantleColumn[supportSlot] * columnScale) / normalizer)
                    : 0.0;
            if (storeNormalizedWeights) {
                workspace.normalizedSupportWeights[supportSlot] = normalizedWeight;
            }
            world::accumulate(columnSolidAngleSum,
                              normalizedWeight * surfaceGrid.cellSolidAnglesSteradians[surfaceCell]);
        }
        const double currentSolidAngle = world::combined(columnSolidAngleSum);
        const double targetSolidAngle = workspace.targetColumnSolidAngles[column];
        workspace.currentColumnSolidAngles[column] = currentSolidAngle;
        workspace.dualGradient[column] = currentSolidAngle - targetSolidAngle;
        world::accumulate(objectiveSum, -targetSolidAngle * potentials[column]);
        if (targetSolidAngle > 0.0) {
            maximumRelativeError =
                std::max(maximumRelativeError, std::abs(currentSolidAngle - targetSolidAngle) / targetSolidAngle);
        }
    }
    dualObjectiveOutput = world::combined(objectiveSum);
    maximumRelativeColumnErrorOutput = maximumRelativeError;
}

void solveSinkhornNewtonDirection(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                  const MantleToSurfaceGridMapping& mapping, double maximumRelativeColumnError,
                                  SinkhornDualWorkspace& workspace) noexcept {
    constexpr std::uint32_t maximumConjugateGradientIterations = 96U;
    const std::uint32_t mantleColumnCount = mapping.mantleColumnCount;

    double maximumDiagonal = 0.0;
    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        const std::uint32_t supportBegin = mapping.barycentricSupportOffsetsByMantleColumn[column];
        const std::uint32_t supportEnd = mapping.barycentricSupportOffsetsByMantleColumn[column + 1U];
        world::CompensatedSum diagonalSum{};
        for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
            const std::uint32_t surfaceCell = mapping.barycentricSupportCellsByMantleColumn[supportSlot];
            const double weight = workspace.normalizedSupportWeights[supportSlot];
            world::accumulate(diagonalSum,
                              surfaceGrid.cellSolidAnglesSteradians[surfaceCell] * weight * (1.0 - weight));
        }
        workspace.hessianDiagonal[column] = world::combined(diagonalSum);
        maximumDiagonal = std::max(maximumDiagonal, workspace.hessianDiagonal[column]);
    }
    const double diagonalFloor = 1.0e-18 * std::max(maximumDiagonal, 1.0e-30);
    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        workspace.inverseHessianDiagonal[column] =
            workspace.hessianDiagonal[column] > diagonalFloor ? (1.0 / workspace.hessianDiagonal[column]) : 0.0;
    }

    const auto applySymmetricPreconditioner = [&](const std::vector<double>& inputResidual,
                                                  std::vector<double>& outputVector) noexcept {
        outputVector = inputResidual;
        subtractVectorMean(outputVector);
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            outputVector[column] *= workspace.inverseHessianDiagonal[column];
        }
        subtractVectorMean(outputVector);
    };

    const auto applyHessianVectorProduct = [&](const std::vector<double>& inputDirection,
                                               std::vector<double>& outputAction) noexcept {
        std::ranges::fill(workspace.surfaceMeanSearchDirection, 0.0);
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            const std::uint32_t supportBegin = mapping.barycentricSupportOffsetsByMantleColumn[column];
            const std::uint32_t supportEnd = mapping.barycentricSupportOffsetsByMantleColumn[column + 1U];
            const double directionValue = inputDirection[column];
            for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                const std::uint32_t surfaceCell = mapping.barycentricSupportCellsByMantleColumn[supportSlot];
                workspace.surfaceMeanSearchDirection[surfaceCell] +=
                    workspace.normalizedSupportWeights[supportSlot] * directionValue;
            }
        }
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            const std::uint32_t supportBegin = mapping.barycentricSupportOffsetsByMantleColumn[column];
            const std::uint32_t supportEnd = mapping.barycentricSupportOffsetsByMantleColumn[column + 1U];
            const double directionValue = inputDirection[column];
            world::CompensatedSum actionSum{};
            for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                const std::uint32_t surfaceCell = mapping.barycentricSupportCellsByMantleColumn[supportSlot];
                const double weight = workspace.normalizedSupportWeights[supportSlot];
                world::accumulate(actionSum, surfaceGrid.cellSolidAnglesSteradians[surfaceCell] * weight *
                                                 (directionValue - workspace.surfaceMeanSearchDirection[surfaceCell]));
            }
            outputAction[column] = world::combined(actionSum);
        }
    };

    std::ranges::fill(workspace.newtonStep, 0.0);
    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        workspace.conjugateResidual[column] = -workspace.dualGradient[column];
    }
    const double initialResidualNormSquared =
        computeCompensatedInnerProduct(workspace.conjugateResidual, workspace.conjugateResidual);
    const double forcingFactor = std::clamp(0.1 * maximumRelativeColumnError, 1.0e-7, 1.0e-3);
    const double residualNormSquaredTarget =
        (forcingFactor * forcingFactor) * std::max(initialResidualNormSquared, 1.0e-60);
    applySymmetricPreconditioner(workspace.conjugateResidual, workspace.preconditionedResidual);
    workspace.searchDirection = workspace.preconditionedResidual;
    double residualDotPreconditioned =
        computeCompensatedInnerProduct(workspace.conjugateResidual, workspace.preconditionedResidual);

    for (std::uint32_t conjugateGradientIteration = 0U; conjugateGradientIteration < maximumConjugateGradientIterations;
         ++conjugateGradientIteration) {
        if (!(residualDotPreconditioned > 0.0)) {
            break;
        }
        applyHessianVectorProduct(workspace.searchDirection, workspace.hessianAction);
        const double directionCurvature =
            computeCompensatedInnerProduct(workspace.searchDirection, workspace.hessianAction);
        if (!(directionCurvature > 1.0e-30 * std::max(maximumDiagonal, 1.0e-30))) {
            break;
        }
        const double stepScale = residualDotPreconditioned / directionCurvature;
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            workspace.newtonStep[column] += stepScale * workspace.searchDirection[column];
            workspace.conjugateResidual[column] -= stepScale * workspace.hessianAction[column];
        }
        if (computeCompensatedInnerProduct(workspace.conjugateResidual, workspace.conjugateResidual) <=
            residualNormSquaredTarget) {
            break;
        }
        applySymmetricPreconditioner(workspace.conjugateResidual, workspace.preconditionedResidual);
        const double nextResidualDotPreconditioned =
            computeCompensatedInnerProduct(workspace.conjugateResidual, workspace.preconditionedResidual);
        const double directionBeta = nextResidualDotPreconditioned / residualDotPreconditioned;
        for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
            workspace.searchDirection[column] =
                workspace.preconditionedResidual[column] + directionBeta * workspace.searchDirection[column];
        }
        residualDotPreconditioned = nextResidualDotPreconditioned;
    }
    subtractVectorMean(workspace.newtonStep);
}

} // namespace derivean::simulation::sphericalMultigrid::detail
