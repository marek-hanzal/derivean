// Cohesive hydrostatic column relaxation solver (411 lines): establishes pre-relaxation hydrostatic overburden
// pressures on post-transfer cell states, solves exact adiabatic thermal enthalpy shifts, converges self-gravity
// shell radii, and applies zero-mean Love (1909) / Murray & Dermott (1999) degree-2 equilibrium tidal displacement.
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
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
namespace {

constexpr double gravitationalConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

struct ColumnOverburdenResult {
    double bottomPressurePascals = 0.0;
    std::uint64_t pressureClamps = 0U;
    std::uint64_t gravityClamps = 0U;
};

[[nodiscard]] ColumnOverburdenResult computeColumnOverburdenPressures(
    std::uint32_t columnIndex, std::uint32_t radialLayerCount, std::span<const double> innerRadii,
    std::span<const double> outerRadii, std::span<const double> volumes, std::span<const double> cellMasses,
    std::span<const double> shellMasses, std::span<const double> enclosedMassBelowLayer,
    std::span<const thermodynamics::BoundComposition> compositions, std::span<double> cellPressuresOut) noexcept {
    double overburdenPressure = 0.0;
    std::uint64_t pressureClamps = 0U;
    for (std::uint32_t reverseStep = 0U; reverseStep < radialLayerCount; ++reverseStep) {
        const std::uint32_t layerIndex = radialLayerCount - 1U - reverseStep;
        const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
        const double innerRadius = innerRadii[cellIndex];
        const double outerRadius = outerRadii[cellIndex];
        const double midpointRadius = 0.5 * (innerRadius + outerRadius);
        const double midpointEnclosedMass = enclosedMassBelowLayer[layerIndex] + 0.5 * shellMasses[layerIndex];
        const double selfGravity =
            midpointRadius > 0.0 ? (gravitationalConstant * midpointEnclosedMass / (midpointRadius * midpointRadius))
                                 : 0.0;
        const double density = cellMasses[cellIndex] / volumes[cellIndex];
        const double deltaPressure = density * selfGravity * (outerRadius - innerRadius);
        const double rawCellPressure = overburdenPressure + 0.5 * deltaPressure;
        const double cellPressure = std::min(rawCellPressure, compositions[cellIndex].maximumPressurePascals);
        if (rawCellPressure > compositions[cellIndex].maximumPressurePascals) {
            ++pressureClamps;
        }
        overburdenPressure += deltaPressure;
        cellPressuresOut[cellIndex] = cellPressure;
    }
    return {overburdenPressure, pressureClamps, 0U};
}

// Applies the exact zero-mean degree-2 Love (1909) / Murray & Dermott (1999 §4.4) equilibrium tidal radial
// displacement delta_R(column) = (h_2 / 2) * alpha_tide * R^2 / g across the converged self-gravity hydrostatic
// shells without double-damping elastic compressibility inside mass-locked 1D columns.
void applyLoveNumberTidalDisplacement(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                      std::uint32_t radialLayerCount, double centralCoreRadiusMeters,
                                      double totalPlanetMassKilograms, double totalSolidAngleSteradians,
                                      std::span<const double> columnTidalCoefficientsPerSecondSquared,
                                      std::span<const CellMechanicalMobility> mobilities,
                                      std::vector<double>& workingInnerRadii, std::vector<double>& workingOuterRadii,
                                      std::vector<double>& workingVolumes) noexcept {
    if (!(totalPlanetMassKilograms > 0.0) || !(totalSolidAngleSteradians > 0.0)) {
        return;
    }
    const std::uint32_t columnCount = grid.totalCellCount;
    bool hasNonZeroTide = false;
    world::CompensatedSum weightedTideSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double coefficient = columnTidalCoefficientsPerSecondSquared[columnIndex];
        if (std::isfinite(coefficient) && coefficient != 0.0) {
            hasNonZeroTide = true;
            world::accumulate(weightedTideSum, grid.cellSolidAnglesSteradians[columnIndex] * coefficient);
        }
    }
    if (!hasNonZeroTide) {
        return;
    }
    const double meanTidalCoefficient = world::combined(weightedTideSum) / totalSolidAngleSteradians;

    std::vector<double> rawSurfaceDisplacementsMeters(columnCount, 0.0);
    world::CompensatedSum weightedDisplacementSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::size_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
        const double surfaceRadius = workingOuterRadii[surfaceCell];
        const double mantleSpan = surfaceRadius - centralCoreRadiusMeters;
        if (!(surfaceRadius > centralCoreRadiusMeters) || !(mantleSpan > 0.0)) {
            continue;
        }
        double columnVolume = 0.0;
        double weightedLoveNumber = 0.0;
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double cellVolume = workingVolumes[cellIndex];
            const double localLoveNumber = fluidDegreeTwoTidalLoveNumber * mobilities[cellIndex].tidalYieldFactor;
            columnVolume += cellVolume;
            weightedLoveNumber += cellVolume * localLoveNumber;
        }
        const double columnLoveNumber =
            columnVolume > 0.0 ? (weightedLoveNumber / columnVolume) : solidElasticDegreeTwoTidalLoveNumber;
        const double surfaceGravity =
            (gravitationalConstant * totalPlanetMassKilograms) / (surfaceRadius * surfaceRadius);
        const double zeroMeanTidalCoefficient =
            columnTidalCoefficientsPerSecondSquared[columnIndex] - meanTidalCoefficient;
        const double rawDisplacement =
            surfaceGravity > 0.0
                ? (0.5 * columnLoveNumber * zeroMeanTidalCoefficient * surfaceRadius * surfaceRadius / surfaceGravity)
                : 0.0;
        const double maximumSafeDisplacement = 0.25 * mantleSpan;
        const double clampedDisplacement =
            std::clamp(rawDisplacement, -maximumSafeDisplacement, maximumSafeDisplacement);
        rawSurfaceDisplacementsMeters[columnIndex] = clampedDisplacement;
        world::accumulate(weightedDisplacementSum, grid.cellSolidAnglesSteradians[columnIndex] * clampedDisplacement);
    }

    const double meanDisplacementMeters = world::combined(weightedDisplacementSum) / totalSolidAngleSteradians;
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::size_t surfaceCell = world::surfaceCellIndex(columnIndex, radialLayerCount);
        const double surfaceRadius = workingOuterRadii[surfaceCell];
        const double mantleSpan = surfaceRadius - centralCoreRadiusMeters;
        if (!(mantleSpan > 0.0)) {
            continue;
        }
        const double zeroMeanDisplacement = rawSurfaceDisplacementsMeters[columnIndex] - meanDisplacementMeters;
        const double clampedDisplacement = std::clamp(zeroMeanDisplacement, -0.25 * mantleSpan, 0.25 * mantleSpan);
        const double radialStretchFactor = 1.0 + clampedDisplacement / mantleSpan;
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        double runningInnerRadius = centralCoreRadiusMeters;
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double displacedOuterRadius =
                centralCoreRadiusMeters +
                (workingOuterRadii[cellIndex] - centralCoreRadiusMeters) * radialStretchFactor;
            workingInnerRadii[cellIndex] = runningInnerRadius;
            workingOuterRadii[cellIndex] = displacedOuterRadius;
            workingVolumes[cellIndex] =
                world::columnCellVolumeCubicMeters(solidAngle, runningInnerRadius, displacedOuterRadius);
            runningInnerRadius = displacedOuterRadius;
        }
    }
}

[[nodiscard]] std::pair<double, std::uint64_t> computeCentralCorePressure(
    std::span<const double> columnBottomPressures, std::span<const double> solidAngles, double totalSolidAngle,
    double centralRadiusMeters, double centralMassKilograms, double maximumCentralPressurePascals) noexcept {
    world::CompensatedSum weightedBottomPressureSum{};
    for (std::size_t columnIndex = 0U; columnIndex < columnBottomPressures.size(); ++columnIndex) {
        world::accumulate(weightedBottomPressureSum, solidAngles[columnIndex] * columnBottomPressures[columnIndex]);
    }
    const double meanCentralBoundaryPressure =
        totalSolidAngle > 0.0 ? (world::combined(weightedBottomPressureSum) / totalSolidAngle) : 0.0;
    const double centralRadiusSquared = centralRadiusMeters * centralRadiusMeters;
    const double centralSelfPressure = (3.0 * gravitationalConstant * centralMassKilograms * centralMassKilograms) /
                                       (8.0 * std::numbers::pi * centralRadiusSquared * centralRadiusSquared);
    // Exact spherical volume-averaged self-pressure <P - P(R_c)>_V = (2/5) * P_c = 0.4 * P_c.
    const double rawCentralPressure = meanCentralBoundaryPressure + 0.4 * centralSelfPressure;
    const double clampedCentralPressure = std::min(rawCentralPressure, maximumCentralPressurePascals);
    const std::uint64_t clampCount = rawCentralPressure > maximumCentralPressurePascals ? 1U : 0U;
    return {clampedCentralPressure, clampCount};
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

    const auto validatedLaws = thermodynamics::validateComponentLaws(laws);
    if (!validatedLaws) {
        return std::unexpected(
            std::format("Hydrostatic composition bind failed at cell 0: {}", validatedLaws.error().reason));
    }

    std::vector<thermodynamics::BoundComposition> compositions(totalCells);
    std::vector<double> cellMasses(totalCells, 0.0);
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

    const std::vector<double> previousEnergies = fields.internalEnergyJoules;
    const std::vector<double> previousVolumes = fields.volumeCubicMeters;
    const std::vector<double> previousSurfaceRadii = fields.surfaceRadiusMeters;
    const double meanSurfaceRadiusBefore =
        computeSolidAngleWeightedMeanRadius(previousSurfaceRadii, grid.cellSolidAnglesSteradians);
    const double gravitationalBindingEnergyBefore = computeSphericalShellGravitationalBindingEnergyJoules(fields);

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

    // Establish pre-relaxation hydrostatic overburden pressures on the post-transfer cell state so isochoric thermal
    // pressure spikes and open-cell mass/phase transfers never manufacture spurious adiabatic heating.
    std::vector<double> previousPressures(totalCells, 0.0);
    std::vector<double> columnBottomPressures(columnCount, 0.0);
    dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) {
        const auto overburden = computeColumnOverburdenPressures(
            columnIndex, radialLayerCount, fields.innerRadiusMeters, fields.outerRadiusMeters, fields.volumeCubicMeters,
            cellMasses, shellMasses, enclosedMassBelowLayer, compositions, previousPressures);
        columnBottomPressures[columnIndex] = overburden.bottomPressurePascals;
    });
    previousPressures[0] =
        computeCentralCorePressure(columnBottomPressures, grid.cellSolidAnglesSteradians, totalSolidAngle,
                                   fields.coreInnerRadiusMeters, cellMasses[0], compositions[0].maximumPressurePascals)
            .first;

    std::vector<double> workingInnerRadii = fields.innerRadiusMeters;
    std::vector<double> workingOuterRadii = fields.outerRadiusMeters;
    std::vector<double> workingVolumes = fields.volumeCubicMeters;
    std::vector<double> nextVolumes = fields.volumeCubicMeters;
    std::vector<double> nextEnergies = previousEnergies;
    std::vector<double> independentAdiabaticWork(totalCells, 0.0);
    std::vector<std::uint8_t> cellEnergyFloorClamped(totalCells, 0U);
    std::vector<double> workingTargetPressures = previousPressures;
    std::vector<double> lastSolvedPressures(totalCells, -1.0);
    std::vector<double> columnMaximumRelativeChanges(columnCount, 0.0);
    std::vector<std::uint64_t> columnPressureClampCounts(columnCount, 0U);
    std::vector<std::uint64_t> columnGravityClampCounts(columnCount, 0U);
    std::uint64_t centralPressureClampCount = 0U;
    double workingCentralRadius = fields.coreInnerRadiusMeters;

    const std::uint32_t maximumIterations = std::max<std::uint32_t>(1U, configuration.maximumHydrostaticIterations);
    std::uint32_t iterationCount = 0U;
    std::vector<std::uint8_t> columnConverged(columnCount, 0U);
    bool centralCoreConverged = false;

    for (std::uint32_t iteration = 0U; iteration < maximumIterations; ++iteration) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Hydrostatic equilibrium relaxation cancelled");
        }

        // 1. Parallel column overburden integration from free outer surface (P = 0) inward + adiabatic enthalpy solve.
        dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) {
            if (centralCoreConverged && columnConverged[columnIndex] != 0U) {
                return;
            }
            const auto overburden = computeColumnOverburdenPressures(
                columnIndex, radialLayerCount, workingInnerRadii, workingOuterRadii, workingVolumes, cellMasses,
                shellMasses, enclosedMassBelowLayer, compositions, workingTargetPressures);
            for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
                const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                const double cellPressure = workingTargetPressures[cellIndex];
                const double previousSolvedPressure = lastSolvedPressures[cellIndex];
                if (previousSolvedPressure < 0.0 ||
                    std::abs(cellPressure - previousSolvedPressure) > 1.0e-11 * std::max(cellPressure, 1.0)) {
                    const auto solution =
                        solveCellAdiabaticVolume(compositions[cellIndex], previousPressures[cellIndex],
                                                 previousEnergies[cellIndex], cellPressure);
                    nextVolumes[cellIndex] = solution.volumeCubicMeters;
                    nextEnergies[cellIndex] = solution.internalEnergyJoules;
                    independentAdiabaticWork[cellIndex] = solution.adiabaticEnthalpyWorkJoules;
                    cellEnergyFloorClamped[cellIndex] = solution.energyFloorClamped ? 1U : 0U;
                    lastSolvedPressures[cellIndex] = cellPressure;
                }
            }
            columnBottomPressures[columnIndex] = overburden.bottomPressurePascals;
            columnPressureClampCounts[columnIndex] = overburden.pressureClamps;
            columnGravityClampCounts[columnIndex] = overburden.gravityClamps;
        });

        // 2. Deterministic solid-angle-weighted central boundary pressure reduction + central ball solve.
        const auto [centralPressure, centralClampCount] =
            computeCentralCorePressure(columnBottomPressures, grid.cellSolidAnglesSteradians, totalSolidAngle,
                                       workingCentralRadius, cellMasses[0], compositions[0].maximumPressurePascals);
        centralPressureClampCount = centralClampCount;
        workingTargetPressures[0] = centralPressure;
        const auto centralSolution =
            solveCellAdiabaticVolume(compositions[0], previousPressures[0], previousEnergies[0], centralPressure);
        nextEnergies[0] = centralSolution.internalEnergyJoules;
        independentAdiabaticWork[0] = centralSolution.adiabaticEnthalpyWorkJoules;
        cellEnergyFloorClamped[0] = centralSolution.energyFloorClamped ? 1U : 0U;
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

    // Independently evaluate hydrostatic mechanical compression work W_mech = -sum_i P_bar_i * (V_after_i - V_before_i)
    // on the self-gravity hydrostatic equilibrium before applying zero-mean degree-2 Love tidal displacement.
    world::CompensatedSum mechanicalWorkSum{};
    std::uint64_t adiabaticEnergyFloorClampCount = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        const double meanPressure = 0.5 * (previousPressures[cellIndex] + workingTargetPressures[cellIndex]);
        world::accumulate(mechanicalWorkSum, -meanPressure * (workingVolumes[cellIndex] - previousVolumes[cellIndex]));
        adiabaticEnergyFloorClampCount += cellEnergyFloorClamped[cellIndex];
    }

    const double totalPlanetMass = enclosedMassBelowLayer.back();
    applyLoveNumberTidalDisplacement(grid, radialLayerCount, workingCentralRadius, totalPlanetMass, totalSolidAngle,
                                     columnTidalCoefficientsPerSecondSquared, mobilities, workingInnerRadii,
                                     workingOuterRadii, workingVolumes);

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
    return finalizeHydrostaticFields(fields, nextEnergies, independentAdiabaticWork, world::combined(mechanicalWorkSum),
                                     gravitationalBindingEnergyBefore, previousSurfaceRadii, meanSurfaceRadiusBefore,
                                     iterationCount, pressureCeilingClampCount, gravityFloorClampCount,
                                     adiabaticEnergyFloorClampCount);
}

} // namespace derivean::simulation::radialMechanics
