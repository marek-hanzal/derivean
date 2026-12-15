#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "radial-mechanics/fn/ColumnWorkDispatch.hpp"
#include "radial-mechanics/fn/SolveCellAdiabaticVolume.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

[[nodiscard]] double computeSolidAngleWeightedMeanRadius(std::span<const double> surfaceRadiiMeters,
                                                         std::span<const double> solidAnglesSteradians) noexcept {
    world::CompensatedSum weightedSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::size_t index = 0U; index < surfaceRadiiMeters.size(); ++index) {
        world::accumulate(weightedSum, surfaceRadiiMeters[index] * solidAnglesSteradians[index]);
        world::accumulate(solidAngleSum, solidAnglesSteradians[index]);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);
    return totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 0.0;
}

} // namespace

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

    std::vector<thermodynamics::BoundComposition> compositions;
    compositions.reserve(totalCells);
    std::vector<double> cellMasses(totalCells, 0.0);
    std::vector<double> previousPressures(totalCells, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        auto bound = thermodynamics::bindComposition(world::componentsAt(fields, cellIndex), laws);
        if (!bound) {
            return std::unexpected(
                std::format("Hydrostatic composition bind failed at cell {}: {}", cellIndex, bound.error().reason));
        }
        cellMasses[cellIndex] = bound->totalMassKilograms;
        previousPressures[cellIndex] = initialStates[cellIndex].pressurePascals;
        compositions.push_back(std::move(*bound));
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
    std::vector<double> columnBottomPressures(columnCount, 0.0);
    std::vector<double> columnMaximumRelativeChanges(columnCount, 0.0);
    double workingCentralRadius = fields.coreInnerRadiusMeters;

    constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const std::uint32_t maximumIterations = std::max<std::uint32_t>(1U, configuration.maximumHydrostaticIterations);
    std::uint32_t iterationCount = 0U;

    for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Hydrostatic equilibrium relaxation cancelled");
        }

        // 1. Parallel column overburden integration from free outer surface (P = 0) inward + local EOS solve.
        dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) {
            const double tidalCoefficient = columnTidalCoefficientsPerSecondSquared[columnIndex];
            double overburdenPressure = 0.0;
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
                const double effectiveGravity = std::max(0.1 * selfGravity, selfGravity - tidalOutwardAcceleration);
                const double density = cellMasses[cellIndex] / workingVolumes[cellIndex];
                const double deltaPressure = density * effectiveGravity * (outerRadius - innerRadius);
                const double cellPressure =
                    std::min(overburdenPressure + 0.5 * deltaPressure, compositions[cellIndex].maximumPressurePascals);
                overburdenPressure += deltaPressure;

                workingTargetPressures[cellIndex] = cellPressure;
                const auto solution =
                    solveCellAdiabaticVolume(compositions[cellIndex], previousVolumes[cellIndex],
                                             previousPressures[cellIndex], previousEnergies[cellIndex], cellPressure);
                nextVolumes[cellIndex] = solution.volumeCubicMeters;
            }
            columnBottomPressures[columnIndex] = overburdenPressure;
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
        const double centralPressure =
            std::min(meanCentralBoundaryPressure + 0.6 * centralSelfPressure, compositions[0].maximumPressurePascals);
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

        // 3. Parallel exact spherical shell re-stacking outward from workingCentralRadius.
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
        });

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
    fields.centroidMeters[0] = {0.0, 0.0, 0.0};

    double maximumSurfaceDisplacement = 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const auto& direction = grid.cellDirections[columnIndex];
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double centroidRadius = world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[cellIndex],
                                                                                fields.outerRadiusMeters[cellIndex]);
            fields.centroidMeters[cellIndex] = core::scaleVector(direction, centroidRadius);
        }
        const std::size_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
        const double newSurfaceRadius = fields.outerRadiusMeters[surfaceCell];
        fields.surfaceRadiusMeters[columnIndex] = newSurfaceRadius;
        maximumSurfaceDisplacement =
            std::max(maximumSurfaceDisplacement, std::abs(newSurfaceRadius - previousSurfaceRadii[columnIndex]));
    }

    // Apply exact realized reversible trapezoidal pressure-volume work across all cells.
    world::CompensatedSum pressureVolumeWorkSum{};
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double finalEnergy = computeRealizedAdiabaticInternalEnergy(
            previousVolumes[cellIndex], previousPressures[cellIndex], previousEnergies[cellIndex],
            workingTargetPressures[cellIndex], fields.volumeCubicMeters[cellIndex]);
        if (!std::isfinite(finalEnergy) || !(finalEnergy > 0.0)) {
            return std::unexpected(
                std::format("Hydrostatic relaxation produced invalid internal energy at cell {}", cellIndex));
        }
        fields.internalEnergyJoules[cellIndex] = finalEnergy;
        world::accumulate(pressureVolumeWorkSum, finalEnergy - previousEnergies[cellIndex]);
    }

    return HydrostaticRelaxationSummary{
        .pressureVolumeWorkJoules = world::combined(pressureVolumeWorkSum),
        .meanSurfaceRadiusBeforeMeters = meanSurfaceRadiusBefore,
        .meanSurfaceRadiusAfterMeters =
            computeSolidAngleWeightedMeanRadius(fields.surfaceRadiusMeters, grid.cellSolidAnglesSteradians),
        .maximumSurfaceDisplacementMeters = maximumSurfaceDisplacement,
        .iterationCount = iterationCount,
    };
}

} // namespace derivean::simulation::radialMechanics
