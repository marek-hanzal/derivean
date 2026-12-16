// Cohesive hydrostatic column relaxation solver (~258 lines): builds spherical shell mass/pressure profiles,
// hoists validated component laws once, and converges adiabatic cell radii across planetary columns.
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "radial-mechanics/fn/ColumnWorkDispatch.hpp"
#include "radial-mechanics/fn/FinalizeHydrostaticFields.hpp"
#include "radial-mechanics/fn/SolveCellAdiabaticVolume.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <mutex>
#include <numbers>
#include <optional>
#include <vector>

namespace derivean::simulation::radialMechanics {

std::expected<HydrostaticRelaxationSummary, std::string> solveHydrostaticEquilibrium(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    std::span<const CellMechanicalMobility> mobilities, std::span<const double> columnTidalCoefficientsPerSecondSquared,
    std::span<const thermodynamics::ComponentLaw> laws, const RadialMechanicsConfiguration& configuration,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U || totalCells == 0U || initialStates.size() != totalCells ||
        mobilities.size() != totalCells ||
        columnTidalCoefficientsPerSecondSquared.size() != fields.grid->totalCellCount) {
        return std::unexpected("Hydrostatic equilibrium requires consistent fields, states, mobilities, and tides");
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;

    const auto validatedLaws = thermodynamics::validateComponentLaws(laws);
    if (!validatedLaws) {
        return std::unexpected(
            std::format("Hydrostatic composition bind failed at cell 0: {}", validatedLaws.error().reason));
    }

    std::vector<thermodynamics::BoundComposition> compositions(totalCells);
    std::vector<double> cellMasses(totalCells, 0.0);
    std::vector<double> previousPressures(totalCells, 0.0);
    std::atomic<std::size_t> firstFailedCell{totalCells};
    std::mutex bindErrorMutex;
    std::optional<std::string> bindError;
    const auto bindCell = [&](std::size_t cellIndex) {
        auto bound = thermodynamics::bindComposition(world::componentsAt(fields, cellIndex), *validatedLaws);
        if (!bound) {
            const std::lock_guard lock{bindErrorMutex};
            if (cellIndex < firstFailedCell.load(std::memory_order_relaxed)) {
                firstFailedCell.store(cellIndex, std::memory_order_relaxed);
                bindError =
                    std::format("Hydrostatic composition bind failed at cell {}: {}", cellIndex, bound.error().reason);
            }
            return;
        }
        cellMasses[cellIndex] = bound->totalMassKilograms;
        previousPressures[cellIndex] = initialStates[cellIndex].pressurePascals;
        compositions[cellIndex] = std::move(*bound);
    };
    bindCell(0U);
    dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) {
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            bindCell(world::columnCellIndex(columnIndex, layerIndex, radialLayerCount));
        }
    });
    if (bindError) {
        return std::unexpected(std::move(*bindError));
    }

    const std::vector<double> previousVolumes = fields.volumeCubicMeters;
    const std::vector<double> previousEnergies = fields.internalEnergyJoules;
    const std::vector<double> previousSurfaceRadii = fields.surfaceRadiusMeters;
    const double meanSurfaceRadiusBefore =
        computeSolidAngleWeightedMeanRadius(previousSurfaceRadii, grid.cellSolidAnglesSteradians);

    // Precompute deterministic enclosed mass per radial shell (mass per cell is invariant during ALE relaxation).
    std::vector<double> shellMasses(radialLayerCount, 0.0);
    std::vector<double> enclosedMassBelowLayer(static_cast<std::size_t>(radialLayerCount) + 1U, 0.0);
    world::CompensatedSum runningMass{};
    world::accumulate(runningMass, cellMasses[0]);
    enclosedMassBelowLayer[0] = world::combined(runningMass);
    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        world::CompensatedSum layerSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            world::accumulate(layerSum, cellMasses[cellIndex]);
            world::accumulate(runningMass, cellMasses[cellIndex]);
        }
        shellMasses[layerIndex] = world::combined(layerSum);
        enclosedMassBelowLayer[static_cast<std::size_t>(layerIndex) + 1U] = world::combined(runningMass);
    }

    world::CompensatedSum totalSolidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        world::accumulate(totalSolidAngleSum, grid.cellSolidAnglesSteradians[columnIndex]);
    }
    const double totalSolidAngle = world::combined(totalSolidAngleSum);

    std::vector<double> workingInnerRadii = fields.innerRadiusMeters;
    std::vector<double> workingOuterRadii = fields.outerRadiusMeters;
    std::vector<double> workingVolumes = fields.volumeCubicMeters;
    std::vector<double> nextVolumes = fields.volumeCubicMeters;
    std::vector<double> workingTargetPressures = previousPressures;
    std::vector<double> lastSolvedPressures(totalCells, -1.0);
    std::vector<double> columnBottomPressures(columnCount, 0.0);
    std::vector<double> columnMaximumRelativeChanges(columnCount, 0.0);
    std::vector<std::uint64_t> columnPressureClampCounts(columnCount, 0U);
    std::vector<std::uint64_t> columnGravityClampCounts(columnCount, 0U);
    std::uint64_t centralPressureClampCount = 0U;
    double workingCentralRadius = fields.coreInnerRadiusMeters;

    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const std::uint32_t maximumIterations = std::max<std::uint32_t>(1U, configuration.maximumHydrostaticIterations);
    std::uint32_t iterationCount = 0U;
    std::vector<std::uint8_t> columnConverged(columnCount, 0U);
    bool centralCoreConverged = false;

    for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Hydrostatic equilibrium relaxation cancelled");
        }

        // 1. Parallel column overburden integration from free outer surface (P = 0) inward + local EOS solve.
        dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) {
            if (centralCoreConverged && columnConverged[columnIndex] != 0U) {
                return;
            }
            const double tidalCoefficient = columnTidalCoefficientsPerSecondSquared[columnIndex];
            double overburdenPressure = 0.0;
            std::uint64_t pressureClamps = 0U;
            std::uint64_t gravityClamps = 0U;
            for (std::uint32_t reverseStep = 0U; reverseStep < radialLayerCount; ++reverseStep) {
                const std::uint32_t layerIndex = radialLayerCount - 1U - reverseStep;
                const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                const double innerRadius = workingInnerRadii[cellIndex];
                const double outerRadius = workingOuterRadii[cellIndex];
                const double midpointRadius = 0.5 * (innerRadius + outerRadius);
                const double midpointEnclosedMass = enclosedMassBelowLayer[layerIndex] + 0.5 * shellMasses[layerIndex];
                const double selfGravity =
                    midpointRadius > 0.0
                        ? (gravitationalConstant * midpointEnclosedMass / (midpointRadius * midpointRadius))
                        : 0.0;
                const double tidalOutwardAcceleration =
                    mobilities[cellIndex].tidalYieldFactor * tidalCoefficient * midpointRadius;
                const double rawGravity = selfGravity - tidalOutwardAcceleration;
                const double effectiveGravity = std::max(0.1 * selfGravity, rawGravity);
                if (rawGravity < 0.1 * selfGravity) {
                    ++gravityClamps;
                }
                const double density = cellMasses[cellIndex] / workingVolumes[cellIndex];
                const double deltaPressure = density * effectiveGravity * (outerRadius - innerRadius);
                const double rawCellPressure = overburdenPressure + 0.5 * deltaPressure;
                const double cellPressure = std::min(rawCellPressure, compositions[cellIndex].maximumPressurePascals);
                if (rawCellPressure > compositions[cellIndex].maximumPressurePascals) {
                    ++pressureClamps;
                }
                overburdenPressure += deltaPressure;

                workingTargetPressures[cellIndex] = cellPressure;
                const double previousSolvedPressure = lastSolvedPressures[cellIndex];
                if (previousSolvedPressure < 0.0 ||
                    std::abs(cellPressure - previousSolvedPressure) > 1.0e-11 * std::max(cellPressure, 1.0)) {
                    const auto solution = solveCellAdiabaticVolume(compositions[cellIndex], previousVolumes[cellIndex],
                                                                   previousPressures[cellIndex],
                                                                   previousEnergies[cellIndex], cellPressure);
                    nextVolumes[cellIndex] = solution.volumeCubicMeters;
                    lastSolvedPressures[cellIndex] = cellPressure;
                }
            }
            columnBottomPressures[columnIndex] = overburdenPressure;
            columnPressureClampCounts[columnIndex] = pressureClamps;
            columnGravityClampCounts[columnIndex] = gravityClamps;
        });

        // 2. Deterministic solid-angle-weighted central boundary pressure reduction + central ball solve.
        world::CompensatedSum weightedBottomPressureSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            world::accumulate(weightedBottomPressureSum,
                              grid.cellSolidAnglesSteradians[columnIndex] * columnBottomPressures[columnIndex]);
        }
        const double meanCentralBoundaryPressure =
            totalSolidAngle > 0.0 ? (world::combined(weightedBottomPressureSum) / totalSolidAngle) : 0.0;
        const double centralRadiusSquared = workingCentralRadius * workingCentralRadius;
        const double centralSelfPressure = (3.0 * gravitationalConstant * cellMasses[0] * cellMasses[0]) /
                                           (8.0 * std::numbers::pi * centralRadiusSquared * centralRadiusSquared);
        const double rawCentralPressure = meanCentralBoundaryPressure + 0.6 * centralSelfPressure;
        const double centralPressure = std::min(rawCentralPressure, compositions[0].maximumPressurePascals);
        centralPressureClampCount = rawCentralPressure > compositions[0].maximumPressurePascals ? 1U : 0U;
        workingTargetPressures[0] = centralPressure;
        const auto centralSolution = solveCellAdiabaticVolume(compositions[0], previousVolumes[0], previousPressures[0],
                                                              previousEnergies[0], centralPressure);
        const double nextCentralRadius =
            std::cbrt((3.0 * centralSolution.volumeCubicMeters) / (4.0 * std::numbers::pi));
        const double centralRelativeChange =
            std::abs(nextCentralRadius - workingCentralRadius) / std::max(workingCentralRadius, 1.0);
        workingCentralRadius = nextCentralRadius;
        workingInnerRadii[0] = 0.0;
        workingOuterRadii[0] = nextCentralRadius;
        workingVolumes[0] = world::centralCoreVolumeCubicMeters(nextCentralRadius);

        // 3. Parallel exact spherical shell re-stacking outward from workingCentralRadius (always keeps exact core
        // contiguity).
        const bool nextCentralConverged =
            centralRelativeChange <= 0.1 * configuration.hydrostaticRelativeRadiusTolerance;
        dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) {
            const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
            double runningRadius = workingCentralRadius;
            double runningRadiusCubed = workingCentralRadius * workingCentralRadius * workingCentralRadius;
            double columnMaximumChange = 0.0;
            for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
                const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                const double previousOuter = workingOuterRadii[cellIndex];
                runningRadiusCubed += (3.0 * nextVolumes[cellIndex]) / solidAngle;
                const double newOuter = std::cbrt(runningRadiusCubed);
                workingInnerRadii[cellIndex] = runningRadius;
                workingOuterRadii[cellIndex] = newOuter;
                workingVolumes[cellIndex] = world::columnCellVolumeCubicMeters(solidAngle, runningRadius, newOuter);
                columnMaximumChange =
                    std::max(columnMaximumChange, std::abs(newOuter - previousOuter) / std::max(previousOuter, 1.0));
                runningRadius = newOuter;
            }
            columnMaximumRelativeChanges[columnIndex] = columnMaximumChange;
            columnConverged[columnIndex] =
                (columnMaximumChange <= configuration.hydrostaticRelativeRadiusTolerance) ? 1U : 0U;
        });
        centralCoreConverged = nextCentralConverged;

        ++iterationCount;
        const double maximumRelativeChange =
            std::max(centralRelativeChange, *std::ranges::max_element(columnMaximumRelativeChanges));
        if (maximumRelativeChange <= configuration.hydrostaticRelativeRadiusTolerance) {
            break;
        }
    }

    fields.coreInnerRadiusMeters = workingCentralRadius;
    fields.innerRadiusMeters = std::move(workingInnerRadii);
    fields.outerRadiusMeters = std::move(workingOuterRadii);
    fields.volumeCubicMeters = std::move(workingVolumes);
    std::uint64_t pressureCeilingClampCount = centralPressureClampCount;
    std::uint64_t gravityFloorClampCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        pressureCeilingClampCount += columnPressureClampCounts[columnIndex];
        gravityFloorClampCount += columnGravityClampCounts[columnIndex];
    }
    return finalizeHydrostaticFields(fields, previousVolumes, previousPressures, previousEnergies, previousSurfaceRadii,
                                     workingTargetPressures, meanSurfaceRadiusBefore, iterationCount,
                                     pressureCeilingClampCount, gravityFloorClampCount);
}

} // namespace derivean::simulation::radialMechanics
