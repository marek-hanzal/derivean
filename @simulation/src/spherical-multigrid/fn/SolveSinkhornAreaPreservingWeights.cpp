#include "spherical-multigrid/fn/SphericalHierarchyBuilderInternal.hpp"

#include "matter/fn/MaterialTotals.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::sphericalMultigrid::detail {
namespace {

void applyMultiplicativeSinkhornStep(std::uint32_t mantleColumnCount, SinkhornDualWorkspace& workspace) noexcept {
    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        if (workspace.currentColumnSolidAngles[column] > 0.0 && workspace.targetColumnSolidAngles[column] > 0.0) {
            workspace.columnLogPotentials[column] +=
                std::log(workspace.targetColumnSolidAngles[column] / workspace.currentColumnSolidAngles[column]);
        }
    }
    subtractVectorMean(workspace.columnLogPotentials);
}

} // namespace

void solveSinkhornAreaPreservingWeights(const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
                                        const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                        MantleToSurfaceGridMapping& mapping) {
    // Compute Sinkhorn (1964) doubly-stochastic non-negative weights on the canonical 3-corner Delaunay support CSR so
    // every fine surface cell partitions unity across coarse mantle columns (exact mass conservation < 1e-13) AND
    // every coarse mantle column integrates to its exact Voronoi solid angle (exact constant-field preservation in both
    // L_surface -> L_mantle sync and L_mantle -> L_surface deposition).
    const std::uint32_t mantleColumnCount = mantleGrid.totalCellCount;
    const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;
    mapping.areaPreservingSupportWeightsByMantleColumn = mapping.barycentricSupportWeightsByMantleColumn;
    mapping.areaPreservingMantleWeights = mapping.barycentricMantleWeights;
    mapping.areaPreservingSolidAnglesByMantleColumn = mapping.barycentricHatSolidAnglesByMantleColumn;

    const std::uint32_t totalSupportEntries = mapping.barycentricSupportOffsetsByMantleColumn.back();
    if (!(mapping.surfaceSubdivisionLevel > mapping.mantleSubdivisionLevel && totalSupportEntries > 0U)) {
        return;
    }

    world::CompensatedSum totalSurfaceSolidAngleSum{};
    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceCellCount; ++surfaceCell) {
        world::accumulate(totalSurfaceSolidAngleSum, surfaceGrid.cellSolidAnglesSteradians[surfaceCell]);
    }
    world::CompensatedSum totalMantleSolidAngleSum{};
    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        world::accumulate(totalMantleSolidAngleSum, mantleGrid.cellSolidAnglesSteradians[column]);
    }
    const double totalSurfaceSolidAngle = world::combined(totalSurfaceSolidAngleSum);
    const double totalMantleSolidAngle = world::combined(totalMantleSolidAngleSum);
    const double solidAngleNormalizationFactor = (totalSurfaceSolidAngle > 0.0 && totalMantleSolidAngle > 0.0)
                                                     ? (totalSurfaceSolidAngle / totalMantleSolidAngle)
                                                     : 1.0;

    SinkhornDualWorkspace workspace{};
    workspace.targetColumnSolidAngles.assign(mantleColumnCount, 0.0);
    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        workspace.targetColumnSolidAngles[column] =
            mantleGrid.cellSolidAnglesSteradians[column] * solidAngleNormalizationFactor;
    }

    workspace.columnLogPotentials.assign(mantleColumnCount, 0.0);
    workspace.candidatePotentials.assign(mantleColumnCount, 0.0);
    workspace.mantleColumnScales.assign(mantleColumnCount, 1.0);
    workspace.surfaceRowNormalizers.assign(surfaceCellCount, 0.0);
    workspace.normalizedSupportWeights.assign(totalSupportEntries, 0.0);
    workspace.currentColumnSolidAngles.assign(mantleColumnCount, 0.0);
    workspace.dualGradient.assign(mantleColumnCount, 0.0);
    workspace.hessianDiagonal.assign(mantleColumnCount, 0.0);
    workspace.inverseHessianDiagonal.assign(mantleColumnCount, 0.0);
    workspace.newtonStep.assign(mantleColumnCount, 0.0);
    workspace.conjugateResidual.assign(mantleColumnCount, 0.0);
    workspace.preconditionedResidual.assign(mantleColumnCount, 0.0);
    workspace.searchDirection.assign(mantleColumnCount, 0.0);
    workspace.hessianAction.assign(mantleColumnCount, 0.0);
    workspace.surfaceMeanSearchDirection.assign(surfaceCellCount, 0.0);

    constexpr double sinkhornRelativeTolerance = 1.0e-13;
    constexpr std::uint32_t warmStartSinkhornIterations = 8U;
    double dualObjective = 0.0;
    double maximumRelativeColumnError = 1.0;

    for (std::uint32_t warmStartIteration = 0U; warmStartIteration < warmStartSinkhornIterations;
         ++warmStartIteration) {
        evaluateSinkhornDualState(surfaceGrid, mapping, workspace.columnLogPotentials, workspace, dualObjective,
                                  maximumRelativeColumnError, false);
        if (maximumRelativeColumnError < sinkhornRelativeTolerance) {
            break;
        }
        applyMultiplicativeSinkhornStep(mantleColumnCount, workspace);
    }

    // Damped matrix-free Newton-CG on the convex Sinkhorn dual F(u) eliminates slow long-wavelength diffusion
    // across high-resolution spheres (L5/L7 reaches < 1e-13 in ~4 Newton steps).
    constexpr std::uint32_t maximumNewtonIterations = 16U;
    for (std::uint32_t newtonIteration = 0U; newtonIteration < maximumNewtonIterations; ++newtonIteration) {
        evaluateSinkhornDualState(surfaceGrid, mapping, workspace.columnLogPotentials, workspace, dualObjective,
                                  maximumRelativeColumnError, true);
        if (maximumRelativeColumnError < sinkhornRelativeTolerance) {
            break;
        }

        solveSinkhornNewtonDirection(surfaceGrid, mapping, maximumRelativeColumnError, workspace);

        const double directionalDerivative =
            computeCompensatedInnerProduct(workspace.dualGradient, workspace.newtonStep);
        bool acceptedNewtonStep = false;
        if (directionalDerivative < 0.0) {
            double stepLength = 1.0;
            for (std::uint32_t lineSearchAttempt = 0U; lineSearchAttempt < 12U; ++lineSearchAttempt) {
                for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
                    workspace.candidatePotentials[column] =
                        workspace.columnLogPotentials[column] + stepLength * workspace.newtonStep[column];
                }
                subtractVectorMean(workspace.candidatePotentials);
                double candidateObjective = 0.0;
                double candidateMaximumError = 1.0;
                evaluateSinkhornDualState(surfaceGrid, mapping, workspace.candidatePotentials, workspace,
                                          candidateObjective, candidateMaximumError, false);
                if (candidateObjective <= dualObjective + 1.0e-4 * stepLength * directionalDerivative ||
                    candidateMaximumError < maximumRelativeColumnError) {
                    workspace.columnLogPotentials.swap(workspace.candidatePotentials);
                    acceptedNewtonStep = true;
                    break;
                }
                stepLength *= 0.5;
            }
        }
        if (!acceptedNewtonStep) {
            evaluateSinkhornDualState(surfaceGrid, mapping, workspace.columnLogPotentials, workspace, dualObjective,
                                      maximumRelativeColumnError, false);
            applyMultiplicativeSinkhornStep(mantleColumnCount, workspace);
        }
    }

    evaluateSinkhornDualState(surfaceGrid, mapping, workspace.columnLogPotentials, workspace, dualObjective,
                              maximumRelativeColumnError, true);
    for (std::uint32_t column = 0U; column < mantleColumnCount; ++column) {
        const std::uint32_t supportBegin = mapping.barycentricSupportOffsetsByMantleColumn[column];
        const std::uint32_t supportEnd = mapping.barycentricSupportOffsetsByMantleColumn[column + 1U];
        world::CompensatedSum areaPreservingSolidAngleSum{};
        for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
            const std::uint32_t surfaceCell = mapping.barycentricSupportCellsByMantleColumn[supportSlot];
            const double scaledWeight = workspace.normalizedSupportWeights[supportSlot];
            mapping.areaPreservingSupportWeightsByMantleColumn[supportSlot] = scaledWeight;
            world::accumulate(areaPreservingSolidAngleSum,
                              scaledWeight * surfaceGrid.cellSolidAnglesSteradians[surfaceCell]);
        }
        mapping.areaPreservingSolidAnglesByMantleColumn[column] = world::combined(areaPreservingSolidAngleSum);
    }

    for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceCellCount; ++surfaceCell) {
        const auto& stencilColumns = mapping.barycentricMantleColumns[surfaceCell];
        const auto& stencilWeights = mapping.barycentricMantleWeights[surfaceCell];
        const double inverseNormalizer = workspace.surfaceRowNormalizers[surfaceCell] > 0.0
                                             ? (1.0 / workspace.surfaceRowNormalizers[surfaceCell])
                                             : 0.0;
        std::array<double, 3> scaledCornerWeights{0.0, 0.0, 0.0};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double weight = stencilWeights[corner];
            if (weight > 0.0) {
                scaledCornerWeights[corner] =
                    inverseNormalizer * weight * workspace.mantleColumnScales[stencilColumns[corner]];
            }
        }
        mapping.areaPreservingMantleWeights[surfaceCell] = scaledCornerWeights;
    }
}

} // namespace derivean::simulation::sphericalMultigrid::detail
