#include "mesoscale-incision/fn/SolveSubsurfaceFluidTable.hpp"

#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceFluidHelpers.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceLinearCycle.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceMultigrid.hpp"
#include "mesoscale-incision/fn/InternalSubsurfaceSeepageFinalize.hpp"
#include "mesoscale-incision/schema/MesoscaleTileSolverWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::mesoscaleIncision {
namespace {

[[nodiscard]] std::uint32_t solveSubsurfaceFluidGridNonlinearMultigrid(
    std::uint32_t gridSide, bool useFixedHeadOuterBoundary, bool enableLinearMultigridCycle,
    std::uint32_t maximumCycles, std::uint32_t fallbackSweeps, const PorousPermeabilityField& field,
    std::span<const double> surfaceElevationMeters, std::span<const double> rechargeInputCubicMetersPerSecond,
    std::span<double> hydraulicHeadMeters, detail::MesoscaleTileSolverWorkspace& workspace) {
    auto& stencil = workspace.subsurfaceStencil;
    detail::buildSubsurfaceHarmonicConductivityStencil(gridSide, useFixedHeadOuterBoundary, field, stencil);
    if (stencil.activeNodesDescendingBase.empty()) {
        return 1U;
    }

    if (!enableLinearMultigridCycle || gridSide < 24U) {
        std::uint32_t completedSweeps = 0U;
        for (std::uint32_t sweepIndex = 0U; sweepIndex < fallbackSweeps; ++sweepIndex) {
            completedSweeps = sweepIndex + 1U;
            const double deltaMeters = detail::runSymmetricTopologicalNonlinearSweep(
                gridSide, field, surfaceElevationMeters, rechargeInputCubicMetersPerSecond, stencil,
                hydraulicHeadMeters);
            if (deltaMeters < minimumFluidHeadConvergenceToleranceMeters) {
                break;
            }
        }
        return completedSweeps;
    }

    std::uint32_t completedCycles = 0U;
    const double initialDeltaMeters = detail::runSymmetricTopologicalNonlinearSweep(
        gridSide, field, surfaceElevationMeters, rechargeInputCubicMetersPerSecond, stencil, hydraulicHeadMeters);
    if (initialDeltaMeters < minimumFluidHeadConvergenceToleranceMeters) {
        return 1U;
    }
    for (std::uint32_t cycleIndex = 0U; cycleIndex < maximumCycles; ++cycleIndex) {
        detail::runProjectedNewtonMultigridCycle(gridSide, useFixedHeadOuterBoundary, field, surfaceElevationMeters,
                                                 rechargeInputCubicMetersPerSecond, stencil, hydraulicHeadMeters,
                                                 workspace);
        const double postDeltaMeters = detail::runSymmetricTopologicalNonlinearSweep(
            gridSide, field, surfaceElevationMeters, rechargeInputCubicMetersPerSecond, stencil, hydraulicHeadMeters);
        completedCycles = cycleIndex + 1U;
        if (postDeltaMeters < minimumFluidHeadConvergenceToleranceMeters) {
            break;
        }
    }
    return completedCycles;
}

void initializeSubsurfaceHeads(std::uint32_t gridSide, bool useFixedHeadOuterBoundary, bool clampExistingHeads,
                               const PorousPermeabilityField& field, std::span<const double> surfaceElevationMeters,
                               std::span<double> hydraulicHeadMeters) noexcept {
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        const std::uint32_t rowBase = rowIndex * gridSide;
        for (std::uint32_t columnIndex = 0U; columnIndex < gridSide; ++columnIndex) {
            const std::uint32_t nodeIndex = rowBase + columnIndex;
            const double baseMeters = field.sealingBaseElevationMeters[nodeIndex];
            const double surfaceMeters = surfaceElevationMeters[nodeIndex];
            if (field.activePermeableMask[nodeIndex] == 0U) {
                hydraulicHeadMeters[nodeIndex] = surfaceMeters;
            } else if (useFixedHeadOuterBoundary && detail::isGridPerimeterNode(rowIndex, columnIndex, gridSide)) {
                hydraulicHeadMeters[nodeIndex] = baseMeters;
            } else {
                const double seedMeters =
                    clampExistingHeads ? hydraulicHeadMeters[nodeIndex]
                                       : (baseMeters + std::min(0.25 * field.permeableThicknessMeters[nodeIndex], 2.0));
                hydraulicHeadMeters[nodeIndex] = std::clamp(seedMeters, baseMeters, surfaceMeters);
            }
        }
    }
}

void warmStartWithNestedCoarseHierarchy(std::uint32_t fineSide, bool useFixedHeadOuterBoundary,
                                        const PorousPermeabilityField& fineField,
                                        std::span<const double> fineSurfaceMeters, std::span<const double> fineRecharge,
                                        std::span<double> fineHeadMeters,
                                        detail::MesoscaleTileSolverWorkspace& workspace) {
    std::size_t coarseCount = 0U;
    for (std::uint32_t side = fineSide; side > 24U; side = (side + 1U) / 2U) {
        ++coarseCount;
    }
    workspace.nonlinearCoarseLevels.resize(coarseCount);
    for (std::size_t levelIndex = 0U; levelIndex < coarseCount; ++levelIndex) {
        if (levelIndex == 0U) {
            detail::buildCoarseNonlinearFluidLevel(fineSide, fineField, fineSurfaceMeters, fineRecharge,
                                                   workspace.nonlinearCoarseLevels[0U]);
        } else {
            const auto& previousLevel = workspace.nonlinearCoarseLevels[levelIndex - 1U];
            detail::buildCoarseNonlinearFluidLevel(
                previousLevel.gridSide, previousLevel.permeabilityField, previousLevel.surfaceElevationMeters,
                previousLevel.rechargeInputCubicMetersPerSecond, workspace.nonlinearCoarseLevels[levelIndex]);
        }
    }
    for (std::size_t reverseIndex = coarseCount; reverseIndex > 0U; --reverseIndex) {
        auto& level = workspace.nonlinearCoarseLevels[reverseIndex - 1U];
        const bool isCoarsest = reverseIndex == coarseCount;
        if (isCoarsest) {
            initializeSubsurfaceHeads(level.gridSide, useFixedHeadOuterBoundary, false, level.permeabilityField,
                                      level.surfaceElevationMeters, level.hydraulicHeadMeters);
        } else {
            detail::prolongateCoarseSaturatedThicknessToFine(workspace.nonlinearCoarseLevels[reverseIndex],
                                                             level.gridSide, useFixedHeadOuterBoundary,
                                                             level.permeabilityField, level.surfaceElevationMeters,
                                                             level.hydraulicHeadMeters, workspace.seepageDischarges);
        }
        static_cast<void>(solveSubsurfaceFluidGridNonlinearMultigrid(
            level.gridSide, useFixedHeadOuterBoundary, !isCoarsest, 4U, 24U, level.permeabilityField,
            level.surfaceElevationMeters, level.rechargeInputCubicMetersPerSecond, level.hydraulicHeadMeters,
            workspace));
    }
    detail::prolongateCoarseSaturatedThicknessToFine(workspace.nonlinearCoarseLevels[0U], fineSide,
                                                     useFixedHeadOuterBoundary, fineField, fineSurfaceMeters,
                                                     fineHeadMeters, workspace.seepageDischarges);
}

} // namespace

void solveSubsurfaceFluidTable(DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters) {
    const std::uint32_t gridSide = tile.gridSide;
    const std::size_t nodeCount = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    SubsurfaceFluidTable& table = tile.subsurfaceFluidTable;
    const PorousPermeabilityField& field = tile.permeabilityField;

    const bool canWarmStart = table.gridSide == gridSide && table.hydraulicHeadMeters.size() == nodeCount &&
                              table.convergedOuterIterations > 0U && field.activePermeableMask.size() == nodeCount;
    table.gridSide = gridSide;
    table.hydraulicHeadMeters.resize(nodeCount);
    table.saturatedThicknessMeters.assign(nodeCount, 0.0);
    table.rechargeInputCubicMetersPerSecond.assign(nodeCount, 0.0);
    table.boundaryOutflowCubicMetersPerSecond.assign(nodeCount, 0.0);
    table.seepageFaces.assign(nodeCount, SeepageFaceDischarge{});
    table.convergedOuterIterations = 0U;
    if (gridSide == 0U || field.activePermeableMask.size() != nodeCount) {
        return;
    }

    const double cellAreaSquareMeters = tile.nodeSpacingMeters * tile.nodeSpacingMeters;
    const double infiltrationFraction = std::clamp(parameters.rechargeInfiltrationFraction, 0.0, 1.0);
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        if (field.activePermeableMask[nodeIndex] != 0U) {
            const double precipitation = nodeIndex < tile.precipitationRateMetersPerSecond.size()
                                             ? std::max(0.0, tile.precipitationRateMetersPerSecond[nodeIndex])
                                             : 0.0;
            table.rechargeInputCubicMetersPerSecond[nodeIndex] =
                precipitation * infiltrationFraction * cellAreaSquareMeters;
        }
    }
    table.totalRechargeCubicMetersPerSecond =
        detail::computeCompensatedExactSum(table.rechargeInputCubicMetersPerSecond);
    if (!(table.totalRechargeCubicMetersPerSecond > 0.0)) {
        for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
            table.hydraulicHeadMeters[nodeIndex] = field.sealingBaseElevationMeters[nodeIndex];
        }
        table.totalSeepageCubicMetersPerSecond = 0.0;
        table.totalBoundaryOutflowCubicMetersPerSecond = 0.0;
        table.maximumNodeResidualCubicMetersPerSecond = 0.0;
        table.relativeMassBalanceError = 0.0;
        return;
    }

    auto& workspace = detail::acquireMesoscaleTileSolverWorkspace();
    if (gridSide >= 32U) {
        warmStartWithNestedCoarseHierarchy(gridSide, parameters.useFixedHeadOuterBoundary, field,
                                           tile.surfaceElevationMeters, table.rechargeInputCubicMetersPerSecond,
                                           table.hydraulicHeadMeters, workspace);
    } else {
        initializeSubsurfaceHeads(gridSide, parameters.useFixedHeadOuterBoundary, canWarmStart, field,
                                  tile.surfaceElevationMeters, table.hydraulicHeadMeters);
    }

    const std::uint32_t maximumCycles = gridSide <= 48U ? 24U : 18U;
    table.convergedOuterIterations = solveSubsurfaceFluidGridNonlinearMultigrid(
        gridSide, parameters.useFixedHeadOuterBoundary, gridSide >= 24U, maximumCycles, 48U, field,
        tile.surfaceElevationMeters, table.rechargeInputCubicMetersPerSecond, table.hydraulicHeadMeters, workspace);

    workspace.rowResiduals.assign(gridSide, 0.0);
    for (std::uint32_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
        detail::finalizeSeepageAndBalanceRow(rowIndex, gridSide, parameters.useFixedHeadOuterBoundary, field,
                                             tile.surfaceElevationMeters, table, workspace.rowResiduals[rowIndex]);
    }
    workspace.seepageDischarges.resize(nodeCount);
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        workspace.seepageDischarges[nodeIndex] = table.seepageFaces[nodeIndex].dischargeCubicMetersPerSecond;
    }
    table.totalSeepageCubicMetersPerSecond = detail::computeCompensatedExactSum(workspace.seepageDischarges);
    table.totalBoundaryOutflowCubicMetersPerSecond =
        detail::computeCompensatedExactSum(table.boundaryOutflowCubicMetersPerSecond);
    table.maximumNodeResidualCubicMetersPerSecond = 0.0;
    for (const double residual : workspace.rowResiduals) {
        table.maximumNodeResidualCubicMetersPerSecond =
            std::max(table.maximumNodeResidualCubicMetersPerSecond, residual);
    }
    const double totalOutflow = table.totalSeepageCubicMetersPerSecond + table.totalBoundaryOutflowCubicMetersPerSecond;
    table.relativeMassBalanceError = std::abs(table.totalRechargeCubicMetersPerSecond - totalOutflow) /
                                     std::max(table.totalRechargeCubicMetersPerSecond, 1.0e-18);
}

} // namespace derivean::engine::mesoscaleIncision
