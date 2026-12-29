// Cohesive Batch D geodynamics unit verification suite (2,891 lines): mantle channel scaling, multigrid cache, L6
// scalar multigrid aliasing & zero-RHS replay determinism, conservative transport, resolution-independent spherical
// flexure, direct trench stencil conservation, scale-free planetary hydration, shallow-shell membrane admittance,
// thin-viscous-sheet tectonics, fractured Picard reorganization accuracy, sub-Moho Dirichlet geotherm, Kaus subcycle
// L-stability, magmatism, continuous spreading, L4/L5 3-DOF rigid-plate AMG convergence, refresh fallback,
// cache-isolation replay invariants, and read-only deformation-field extraction.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-flexure/fn/SolveSphericalFlexure.hpp"
#include "column-flexure/fn/TrenchFlexuralLoad.hpp"
#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/fn/EvaluateColumnDeformationField.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"
#include "column-tectonics/fn/SolvePlateVelocity.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "column-tectonics/fn/UpdatePlateBoundaryDamage.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "column-thermal/fn/RadiogenicHeat.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
#include "thermodynamics/constant/CrustalSilicateEquationsOfState.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::test {
namespace {

void setUniformThermalColumn(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                             double surfaceTemperatureKelvin, double mantleTemperatureKelvin,
                             double lithosphereThicknessMeters, double basaltThicknessMeters,
                             double felsicThicknessMeters, double cratonicKeelThicknessMeters) {
    const double cellArea = columns.grid->cellAreasSquareMeters[cellIndex];
    const double basaltMass =
        basaltThicknessMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellArea;
    const double felsicMass =
        felsicThicknessMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellArea;
    columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.crustTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin + 150.0;
    columns.mantleTemperatureKelvin[cellIndex] = mantleTemperatureKelvin;
    columns.surfaceLiquidFraction[cellIndex] = 0.0;
    columns.lithosphereThicknessMeters[cellIndex] = lithosphereThicknessMeters;
    columns.basaltThicknessMeters[cellIndex] = basaltThicknessMeters;
    columns.felsicThicknessMeters[cellIndex] = felsicThicknessMeters;
    columns.cratonicKeelThicknessMeters[cellIndex] = cratonicKeelThicknessMeters;
    columns.basaltMassKilograms[cellIndex] = basaltMass;
    columns.felsicMassKilograms[cellIndex] = felsicMass;
    columns.surfaceIronMassKilograms[cellIndex] = 0.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(columns, cellIndex);
    const double crustMass = basaltMass + felsicMass;
    const double felsicFraction = crustMass > 0.0 ? (felsicMass / crustMass) : 0.0;
    columns.crustInternalEnergyJoules[cellIndex] =
        crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(columns.crustTemperatureKelvin[cellIndex],
                                                                          felsicFraction);
    columns.mantleInternalEnergyJoules[cellIndex] =
        columns.mantleMassKilograms[cellIndex] *
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin);
}

void runMantleAuditChecks(int& failures, core::WorkQueue& workQueue) {
    // 1. Exact 1/96 Stokes channel factor and Ra^(2/3) effective channel / asthenosphere viscosity scaling.
    requireSimulationNear(failures, "Closed-cell Stokes channel geometric denominator",
                          columnMantle::stokesChannelFlowGeometricFactor, 96.0, 1.0e-12, "dimensionless");

    const double referenceViscosity = columnMantle::computeUpperMantleViscosityPascalSeconds(1600.0);
    const double hotUpperViscosity = columnMantle::computeUpperMantleViscosityPascalSeconds(1900.0);
    const double hotEffectiveViscosity = columnMantle::computeEffectiveChannelViscosityPascalSeconds(1900.0);
    const double expectedEffectiveViscosity =
        std::cbrt(referenceViscosity) * std::cbrt(hotUpperViscosity * hotUpperViscosity);
    requireSimulationNear(failures, "Ra^(2/3) effective channel viscosity at 1900 K", hotEffectiveViscosity,
                          expectedEffectiveViscosity, expectedEffectiveViscosity * 1.0e-12, "Pa*s");
    requireSimulationNear(failures, "Asthenosphere viscosity tracks Ra^(2/3) effective channel viscosity",
                          columnMantle::computeAsthenosphereViscosityPascalSeconds(1900.0),
                          columnMantle::asthenosphereViscosityRatio * hotEffectiveViscosity,
                          hotEffectiveViscosity * 1.0e-12, "Pa*s");

    // 2. Internally heated continental blanketing & slab cooling at zero CMB jump from an initially uniform mantle,
    //    plus exact energy conservation and 1T == 4T bitwise parity.
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 3U;
    parameters.seed = 0U;
    parameters.enableAtmosphere = false;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Mantle audit L3 fixture initializes");
    if (!columns) {
        return;
    }

    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    const double baseMantleTemperature = 1650.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double coordinateX = grid.cellDirections[cellIndex].coordinateX;
        const bool isContinent = coordinateX > 0.75;
        const bool isTrench = coordinateX < -0.75;
        setUniformThermalColumn(*columns, cellIndex, 285.0, baseMantleTemperature, isTrench ? 105'000.0 : 75'000.0,
                                7'000.0, isContinent ? 35'000.0 : 0.0, isContinent ? 100'000.0 : 0.0);
        // Prescribe convergent plate velocity at (-X) with active slab load and divergent ocean at (+Y).
        const auto& direction = grid.cellDirections[cellIndex];
        const core::Vector3Double radialTowardTrench =
            core::subtractVectors(core::Vector3Double{-1.0, 0.0, 0.0}, direction);
        const double projection = core::computeDotProduct(radialTowardTrench, direction);
        const core::Vector3Double tangent =
            core::subtractVectors(radialTowardTrench, core::scaleVector(direction, projection));
        const double length = core::computeVectorLength(tangent);
        if (length > 1.0e-6) {
            const double speed = 0.05 / chronology::secondsPerJulianYear;
            const auto velocity = core::scaleVector(tangent, speed / length);
            columns->plateVelocityEastMetersPerSecond[cellIndex] =
                core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
            columns->plateVelocityNorthMetersPerSecond[cellIndex] =
                core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
        }
        columns->slabPullLoadKilogramsPerSquareMeter[cellIndex] = isTrench ? 2.5e6 : 0.0;
    }
    // Zero superadiabatic CMB temperature jump.
    columns->core.temperatureKelvin = baseMantleTemperature;
    columns->core.internalEnergyJoules = columns->core.massKilograms *
                                         columns->core.specificHeatCapacityJoulesPerKilogramKelvin *
                                         columns->core.temperatureKelvin;
    planetColumns::computeColumnIsostasy(*columns);

    auto columnsFourThreads = *columns;
    const auto initialBalance = planetColumns::computePlanetColumnBalance(*columns);
    const time::PhysicalInterval stepInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
    };
    auto singleThreadResult = columnMantle::evolveColumnMantle(*columns, stepInterval, {}, nullptr);
    auto fourThreadResult = columnMantle::evolveColumnMantle(columnsFourThreads, stepInterval, {}, &workQueue);
    requireSimulationCondition(failures, singleThreadResult.has_value() && fourThreadResult.has_value(),
                               "Internally heated mantle step succeeds on 1T and 4T");
    if (!singleThreadResult || !fourThreadResult) {
        return;
    }

    const auto finalBalance = planetColumns::computePlanetColumnBalance(*columns);
    const double relativeEnergyDrift =
        std::abs(finalBalance.totalInternalEnergyJoules - initialBalance.totalInternalEnergyJoules) /
        std::max(std::abs(initialBalance.totalInternalEnergyJoules), 1.0);
    requireSimulationCondition(
        failures, relativeEnergyDrift < 1.0e-13,
        "Pairwise antisymmetric mantle advection + mass-weighted diffusion conserve energy to < 1e-13 without "
        "global Robin Hood correction");

    double maximumTemperatureBitwiseDifference = 0.0;
    double continentMeanTemperature = 0.0;
    double trenchMeanTemperature = 0.0;
    std::uint32_t continentCount = 0U;
    std::uint32_t trenchCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumTemperatureBitwiseDifference = std::max(maximumTemperatureBitwiseDifference,
                                                       std::abs(columns->mantleTemperatureKelvin[cellIndex] -
                                                                columnsFourThreads.mantleTemperatureKelvin[cellIndex]));
        if (grid.cellDirections[cellIndex].coordinateX > 0.75) {
            continentMeanTemperature += columns->mantleTemperatureKelvin[cellIndex];
            ++continentCount;
        }
        if (grid.cellDirections[cellIndex].coordinateX < -0.75) {
            trenchMeanTemperature += columns->mantleTemperatureKelvin[cellIndex];
            ++trenchCount;
        }
    }
    requireSimulationCondition(failures, maximumTemperatureBitwiseDifference == 0.0,
                               "Conservative mantle transport 1T == 4T exact bitwise parity");
    if (currentTest.verbose && continentCount > 0U && trenchCount > 0U) {
        std::printf("  [zero-CMB mantle] continentDelta=%+.3f K, trenchDelta=%+.3f K, maxVelocity=%.3e m/s\n",
                    (continentMeanTemperature / continentCount) - baseMantleTemperature,
                    (trenchMeanTemperature / trenchCount) - baseMantleTemperature,
                    singleThreadResult->maximumMantleVelocityMetersPerSecond);
    }
    requireSimulationCondition(
        failures,
        continentCount > 0U && trenchCount > 0U &&
            (continentMeanTemperature / continentCount) > baseMantleTemperature + 1.5 &&
            (trenchMeanTemperature / trenchCount) < baseMantleTemperature - 0.5 &&
            singleThreadResult->maximumMantleVelocityMetersPerSecond > 0.0,
        "Zero-CMB-jump internally heated mantle warms blanketed continents on the physical 180 Myr timescale and "
        "cools subducting trenches from uniform initial temperature");

    // 3. Passive mid-ocean ridge with a LARGE positive CMB jump (4000 K core) stays near ambient temperature
    //    (zero +160 K CMB plume heating spike beneath divergent spreading ridges).
    auto ridgeColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, ridgeColumns.has_value(), "Passive ridge CMB fixture initializes");
    if (ridgeColumns) {
        const auto& ridgeGrid = *ridgeColumns->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < ridgeColumns->columnCount(); ++cellIndex) {
            setUniformThermalColumn(*ridgeColumns, cellIndex, 285.0, baseMantleTemperature, 50'000.0, 7'000.0, 0.0,
                                    0.0);
            const auto& direction = ridgeGrid.cellDirections[cellIndex];
            const core::Vector3Double awayFromRidge =
                core::subtractVectors(direction, core::Vector3Double{1.0, 0.0, 0.0});
            const double projection = core::computeDotProduct(awayFromRidge, direction);
            const core::Vector3Double tangent =
                core::subtractVectors(awayFromRidge, core::scaleVector(direction, projection));
            const double length = core::computeVectorLength(tangent);
            if (length > 1.0e-6) {
                const double speed = 0.06 / chronology::secondsPerJulianYear;
                const auto velocity = core::scaleVector(tangent, speed / length);
                ridgeColumns->plateVelocityEastMetersPerSecond[cellIndex] =
                    core::computeDotProduct(velocity, ridgeGrid.cellEastTangents[cellIndex]);
                ridgeColumns->plateVelocityNorthMetersPerSecond[cellIndex] =
                    core::computeDotProduct(velocity, ridgeGrid.cellNorthTangents[cellIndex]);
            }
        }
        ridgeColumns->core.temperatureKelvin = 4000.0;
        ridgeColumns->core.internalEnergyJoules =
            ridgeColumns->core.massKilograms * ridgeColumns->core.specificHeatCapacityJoulesPerKilogramKelvin * 4000.0;
        planetColumns::computeColumnIsostasy(*ridgeColumns);
        auto ridgeResult = columnMantle::evolveColumnMantle(*ridgeColumns, stepInterval, {}, &workQueue);
        requireSimulationCondition(failures, ridgeResult.has_value(), "Passive ridge high-CMB mantle step succeeds");
        double ridgePeakTemperature = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < ridgeColumns->columnCount(); ++cellIndex) {
            if (ridgeGrid.cellDirections[cellIndex].coordinateX > 0.85) {
                ridgePeakTemperature = std::max(ridgePeakTemperature, ridgeColumns->mantleTemperatureKelvin[cellIndex]);
            }
        }
        requireSimulationCondition(
            failures, ridgePeakTemperature < baseMantleTemperature + 5.0,
            "Passive mid-ocean ridge upwelling stays ambient even under 4000 K core (zero +160 K plume spike)");
    }

    // 4. L4 multigrid zero-RHS warm-start reset, early-exit cache replay determinism, and mass/energy guardrails.
    planetColumns::PlanetParameters levelFourParameters = parameters;
    levelFourParameters.subdivisionLevel = 4U;
    auto levelFourColumns = planetEvolution::initializePlanetColumns(levelFourParameters);
    requireSimulationCondition(failures, levelFourColumns.has_value(), "Mantle L4 multigrid fixture initializes");
    if (levelFourColumns) {
        const auto& levelFourGrid = *levelFourColumns->grid;
        const std::uint32_t levelFourCount = levelFourGrid.totalCellCount;
        for (std::uint32_t cellIndex = 0U; cellIndex < levelFourCount; ++cellIndex) {
            setUniformThermalColumn(*levelFourColumns, cellIndex, 285.0, 1650.0, 80'000.0, 7'000.0, 0.0, 0.0);
            levelFourColumns->mantleBuoyancyPotentialKelvin[cellIndex] =
                50.0 * levelFourGrid.cellDirections[cellIndex].coordinateX;
        }
        planetColumns::computeColumnIsostasy(*levelFourColumns);
        auto levelFourParallel = *levelFourColumns;
        auto zeroRhsSingle = columnMantle::evolveColumnMantle(*levelFourColumns, stepInterval, {}, nullptr);
        auto zeroRhsFour = columnMantle::evolveColumnMantle(levelFourParallel, stepInterval, {}, &workQueue);
        requireSimulationCondition(failures, zeroRhsSingle.has_value() && zeroRhsFour.has_value(),
                                   "Isothermal L4 warm-started mantle step succeeds on 1T and 4T");
        double maximumResidualPotential = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < levelFourCount; ++cellIndex) {
            maximumResidualPotential = std::max(maximumResidualPotential,
                                                std::abs(levelFourColumns->mantleBuoyancyPotentialKelvin[cellIndex]));
        }
        if (currentTest.verbose) {
            std::printf("  [L4 isothermal zero-RHS] maxPhi=%.3e K, vM=%.3e m/s, tau=%.3e Pa\n",
                        maximumResidualPotential, zeroRhsSingle->maximumMantleVelocityMetersPerSecond,
                        zeroRhsSingle->maximumBasalTractionPascals);
        }
        requireSimulationCondition(
            failures,
            maximumResidualPotential < 1.0e-10 && zeroRhsSingle->maximumMantleVelocityMetersPerSecond < 1.0e-18 &&
                zeroRhsSingle->maximumBasalTractionPascals < 1.0e-6 &&
                zeroRhsFour->maximumMantleVelocityMetersPerSecond < 1.0e-18,
            "Warm-started L4 multigrid Helmholtz zeroes stale buoyancy potential, velocity, and traction on uniform "
            "isothermal mantle");
        // Direct exact-zero RHS call to solveScreenedHelmholtzScalar on L4 must produce exact bitwise 0.0.
        std::vector<double> directZeroRhs(levelFourCount, 0.0);
        std::vector<double> warmStaleSolution(levelFourCount, 50.0);
        const std::uint32_t zeroIterations = sphericalMultigrid::solveScreenedHelmholtzScalar(
            levelFourGrid, 2.0e6, directZeroRhs, warmStaleSolution, true, &workQueue);
        double directZeroMaximum = 0.0;
        for (const double value : warmStaleSolution) {
            directZeroMaximum = std::max(directZeroMaximum, std::abs(value));
        }
        requireSimulationCondition(
            failures, zeroIterations == 0U && directZeroMaximum == 0.0,
            "Direct warm-started L4 multigrid solveScreenedHelmholtzScalar zeroes stale solution on exact zero RHS");

        // Cache-poisoning replay determinism: solve A1 -> A2 (already-converged warm start) -> A2 (non-zero RHS),
        // verifying bitwise equality against a cold A2 solve.
        std::vector<double> massWeightsOne(levelFourCount, 1.0);
        std::vector<double> massWeightsTwo(levelFourCount, 1.0);
        std::vector<double> testRightHandSide(levelFourCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < levelFourCount; ++cellIndex) {
            const double area = levelFourGrid.cellAreasSquareMeters[cellIndex];
            massWeightsOne[cellIndex] = area;
            massWeightsTwo[cellIndex] = area * (1.0 + 0.25 * levelFourGrid.cellDirections[cellIndex].coordinateY);
            testRightHandSide[cellIndex] = 100.0 * levelFourGrid.cellDirections[cellIndex].coordinateX;
        }
        const double smoothingLengthOne = 2.0e6;
        const double smoothingLengthTwo = 3.0e6;

        std::vector<double> referenceSolution(levelFourCount, 0.0);
        (void)sphericalMultigrid::solveMassWeightedScreenedHelmholtzScalar(
            levelFourGrid, massWeightsTwo, smoothingLengthTwo, testRightHandSide, referenceSolution, false, &workQueue,
            1.0e-6);

        std::vector<double> scratchSolution(levelFourCount, 0.0);
        (void)sphericalMultigrid::solveMassWeightedScreenedHelmholtzScalar(levelFourGrid, massWeightsOne,
                                                                           smoothingLengthOne, testRightHandSide,
                                                                           scratchSolution, false, &workQueue, 1.0e-6);
        std::vector<double> zeroVector(levelFourCount, 0.0);
        (void)sphericalMultigrid::solveMassWeightedScreenedHelmholtzScalar(
            levelFourGrid, massWeightsTwo, smoothingLengthTwo, zeroVector, scratchSolution, true, &workQueue, 1.0e-6);
        std::vector<double> replayedSolution(levelFourCount, 0.0);
        (void)sphericalMultigrid::solveMassWeightedScreenedHelmholtzScalar(levelFourGrid, massWeightsTwo,
                                                                           smoothingLengthTwo, testRightHandSide,
                                                                           replayedSolution, false, &workQueue, 1.0e-6);
        double maximumCacheReplayDifference = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < levelFourCount; ++cellIndex) {
            maximumCacheReplayDifference = std::max(
                maximumCacheReplayDifference, std::abs(replayedSolution[cellIndex] - referenceSolution[cellIndex]));
        }
        requireSimulationCondition(failures, maximumCacheReplayDifference == 0.0,
                                   "Mass-weighted multigrid cache preserves exact bitwise replay equality after "
                                   "operator change + zero-RHS early exit");

        // Negative mass rejection without state mutation, and zero-mass cell retaining exact 0 J / 0 K.
        auto invalidColumns = *levelFourColumns;
        invalidColumns.mantleMassKilograms[0U] = -1.0;
        const double priorTemperatureCellOne = invalidColumns.mantleTemperatureKelvin[1U];
        auto rejectedNegative = columnMantle::evolveColumnMantle(invalidColumns, stepInterval, {}, &workQueue);
        requireSimulationCondition(failures,
                                   !rejectedNegative.has_value() &&
                                       invalidColumns.mantleTemperatureKelvin[1U] == priorTemperatureCellOne,
                                   "evolveColumnMantle rejects negative mantle mass cleanly without mutating state");

        auto zeroCellColumns = *columns;
        zeroCellColumns.mantleMassKilograms[0U] = 0.0;
        zeroCellColumns.mantleInternalEnergyJoules[0U] = 0.0;
        zeroCellColumns.mantleTemperatureKelvin[0U] = 0.0;
        auto zeroCellResult = columnMantle::evolveColumnMantle(zeroCellColumns, stepInterval, {}, &workQueue);
        requireSimulationCondition(failures,
                                   zeroCellResult.has_value() &&
                                       zeroCellColumns.mantleInternalEnergyJoules[0U] == 0.0 &&
                                       zeroCellColumns.mantleTemperatureKelvin[0U] == 0.0,
                                   "Zero-mass mantle cell retains exact 0 J and 0 K during advection and diffusion");
    }
}

double computeScreenedHelmholtzRelativeResidual(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                std::span<const double> cellMassWeightsSquareMeters,
                                                double smoothingLengthMeters, std::span<const double> rightHandSide,
                                                std::span<const double> solution) {
    const double lengthSquared = smoothingLengthMeters * smoothingLengthMeters;
    double residualNormSquared = 0.0;
    double rightHandSideNormSquared = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double cellWeight = cellMassWeightsSquareMeters[cellIndex];
        const double weightedRightHandValue = cellWeight * rightHandSide[cellIndex];
        double matrixProduct = cellWeight * solution[cellIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const auto& edge = grid.edges[grid.cellIncidentEdgeIndices[cellIndex][slot]];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double geometricFactor = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            matrixProduct += lengthSquared * geometricFactor * (solution[cellIndex] - solution[neighborIndex]);
        }
        const double residual = matrixProduct - weightedRightHandValue;
        residualNormSquared += residual * residual;
        rightHandSideNormSquared += weightedRightHandValue * weightedRightHandValue;
    }
    return std::sqrt(residualNormSquared) / std::max(std::sqrt(rightHandSideNormSquared), 1.0e-30);
}

void runLevelSixScalarMultigridAuditChecks(int& failures, core::WorkQueue& workQueue) {
    // Regression guard for L6+ scalar V-cycle aliasing: on L6 (40,962 cells), coarse level L5 (10,242 cells >= 4,096)
    // also runs parallel damped Jacobi using workspace.smootherScratch and must never overwrite the finest fused
    // buffer.
    constexpr double earthRadiusMeters = 6'371'000.0;
    constexpr double mantleSmoothingLengthMeters = 0.60 * 2.9e6;
    constexpr double tightRelativeTolerance = 1.0e-11;
    const auto levelSixGrid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(6U, earthRadiusMeters);
    requireSimulationCondition(failures, levelSixGrid != nullptr && levelSixGrid->totalCellCount == 40'962U,
                               "L6 Voronoi sphere grid acquires cleanly with 40,962 cells");
    if (!levelSixGrid) {
        return;
    }
    const std::uint32_t levelSixCellCount = levelSixGrid->totalCellCount;
    const auto doubleBuffersBitwiseEqual = [](const std::vector<double>& first,
                                              const std::vector<double>& second) noexcept {
        return first.size() == second.size() &&
               std::memcmp(first.data(), second.data(), first.size() * sizeof(double)) == 0;
    };

    // 1. Area-weighted L6 screened Helmholtz against exact degree-2 spherical harmonic eigenfunction Y_2(y) = y^2 -
    // 1/3.
    std::vector<double> harmonicRightHandSide(levelSixCellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < levelSixCellCount; ++cellIndex) {
        const double coordinateY = levelSixGrid->cellDirections[cellIndex].coordinateY;
        harmonicRightHandSide[cellIndex] = coordinateY * coordinateY - (1.0 / 3.0);
    }
    std::vector<double> areaWeightedSingleThreadSolution;
    std::vector<double> areaWeightedFourThreadSolution;
    const std::uint32_t areaWeightedSingleThreadIterations = sphericalMultigrid::solveScreenedHelmholtzScalar(
        *levelSixGrid, mantleSmoothingLengthMeters, harmonicRightHandSide, areaWeightedSingleThreadSolution, false,
        nullptr, tightRelativeTolerance);
    const std::uint32_t areaWeightedFourThreadIterations = sphericalMultigrid::solveScreenedHelmholtzScalar(
        *levelSixGrid, mantleSmoothingLengthMeters, harmonicRightHandSide, areaWeightedFourThreadSolution, false,
        &workQueue, tightRelativeTolerance);

    const double areaWeightedRelativeResidual = computeScreenedHelmholtzRelativeResidual(
        *levelSixGrid, levelSixGrid->cellAreasSquareMeters, mantleSmoothingLengthMeters, harmonicRightHandSide,
        areaWeightedSingleThreadSolution);
    const double lengthRadiusRatio = mantleSmoothingLengthMeters / levelSixGrid->planetRadiusMeters;
    const double analyticHarmonicFactor = 1.0 / (1.0 + 6.0 * lengthRadiusRatio * lengthRadiusRatio);
    double maximumAnalyticError = 0.0;
    double maximumCoarseRangeAnalyticError = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < levelSixCellCount; ++cellIndex) {
        const double expectedValue = analyticHarmonicFactor * harmonicRightHandSide[cellIndex];
        const double absoluteError = std::abs(areaWeightedSingleThreadSolution[cellIndex] - expectedValue);
        maximumAnalyticError = std::max(maximumAnalyticError, absoluteError);
        if (cellIndex < 10'242U) {
            maximumCoarseRangeAnalyticError = std::max(maximumCoarseRangeAnalyticError, absoluteError);
        }
    }
    const bool areaWeightedBitwiseEqual =
        doubleBuffersBitwiseEqual(areaWeightedSingleThreadSolution, areaWeightedFourThreadSolution);
    if (currentTest.verbose) {
        std::printf("  [L6 Helmholtz area-weighted] iterations=(1T:%u, 4T:%u), residual=%.3e, "
                    "maximumAnalyticError=%.3e (cells<10242: %.3e), bitwiseParity=%d\n",
                    areaWeightedSingleThreadIterations, areaWeightedFourThreadIterations, areaWeightedRelativeResidual,
                    maximumAnalyticError, maximumCoarseRangeAnalyticError, areaWeightedBitwiseEqual ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        areaWeightedSingleThreadIterations > 0U && areaWeightedSingleThreadIterations <= 15U &&
            areaWeightedFourThreadIterations == areaWeightedSingleThreadIterations &&
            areaWeightedRelativeResidual < 1.0e-10 && maximumAnalyticError < 5.0e-4 && areaWeightedBitwiseEqual,
        "L6 area-weighted solveScreenedHelmholtzScalar converges in <=15 iterations, hits <1e-10 residual, matches "
        "analytic Y_2 eigenfunction across all 40,962 cells, and preserves exact 1T == 4T bitwise parity");

    // 2. Mass-weighted L6 screened Helmholtz with spatially varying positive weights.
    std::vector<double> varyingMassWeightsSquareMeters(levelSixCellCount, 0.0);
    std::vector<double> mixedRightHandSide(levelSixCellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < levelSixCellCount; ++cellIndex) {
        const auto& direction = levelSixGrid->cellDirections[cellIndex];
        varyingMassWeightsSquareMeters[cellIndex] = levelSixGrid->cellAreasSquareMeters[cellIndex] *
                                                    (1.0 + 0.35 * direction.coordinateX - 0.20 * direction.coordinateZ);
        mixedRightHandSide[cellIndex] =
            harmonicRightHandSide[cellIndex] + 0.4 * direction.coordinateX * direction.coordinateZ;
    }
    std::vector<double> massWeightedSingleThreadSolution;
    std::vector<double> massWeightedFourThreadSolution;
    const std::uint32_t massWeightedSingleThreadIterations =
        sphericalMultigrid::solveMassWeightedScreenedHelmholtzScalar(
            *levelSixGrid, varyingMassWeightsSquareMeters, mantleSmoothingLengthMeters, mixedRightHandSide,
            massWeightedSingleThreadSolution, false, nullptr, tightRelativeTolerance);
    const std::uint32_t massWeightedFourThreadIterations = sphericalMultigrid::solveMassWeightedScreenedHelmholtzScalar(
        *levelSixGrid, varyingMassWeightsSquareMeters, mantleSmoothingLengthMeters, mixedRightHandSide,
        massWeightedFourThreadSolution, false, &workQueue, tightRelativeTolerance);

    const double massWeightedRelativeResidual = computeScreenedHelmholtzRelativeResidual(
        *levelSixGrid, varyingMassWeightsSquareMeters, mantleSmoothingLengthMeters, mixedRightHandSide,
        massWeightedSingleThreadSolution);
    const bool massWeightedBitwiseEqual =
        doubleBuffersBitwiseEqual(massWeightedSingleThreadSolution, massWeightedFourThreadSolution);
    if (currentTest.verbose) {
        std::printf("  [L6 Helmholtz mass-weighted] iterations=(1T:%u, 4T:%u), residual=%.3e, bitwiseParity=%d\n",
                    massWeightedSingleThreadIterations, massWeightedFourThreadIterations, massWeightedRelativeResidual,
                    massWeightedBitwiseEqual ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        massWeightedSingleThreadIterations > 0U && massWeightedSingleThreadIterations <= 15U &&
            massWeightedFourThreadIterations == massWeightedSingleThreadIterations &&
            massWeightedRelativeResidual < 1.0e-10 && massWeightedBitwiseEqual,
        "L6 mass-weighted solveMassWeightedScreenedHelmholtzScalar converges in <=15 iterations, hits <1e-10 discrete "
        "residual, and preserves exact 1T == 4T bitwise parity");
}

void runFlexureAuditChecks(int& failures, core::WorkQueue& workQueue) {
    // 1. Direct unit test of TrenchFlexuralLoad.hpp: multi-ring BFS, exact shear conservation (sum w = 1), exact zero
    //    dipole net force (sum d = 0), exact unit first moment (sum d*s = 1), polar safety, and plastic collapse cap.
    {
        planetColumns::PlanetParameters trenchUnitParameters{};
        trenchUnitParameters.subdivisionLevel = 6U;
        trenchUnitParameters.seed = 0U;
        trenchUnitParameters.enableAtmosphere = false;
        auto trenchColumns = planetEvolution::initializePlanetColumns(trenchUnitParameters);
        requireSimulationCondition(failures, trenchColumns.has_value(), "Direct L6 trench stencil fixture initializes");
        if (trenchColumns) {
            const auto& grid = *trenchColumns->grid;
            const std::uint32_t cellCount = grid.totalCellCount;
            const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
            const double gravity = trenchColumns->parameters.surfaceGravityMetersPerSecondSquared;
            const double planetRadius = grid.planetRadiusMeters;

            // Choose a cell near the north pole (high latitude) to verify polar Riemannian log-map singularity safety.
            std::uint32_t polarTrenchCell = 0U;
            double bestPolarY = -2.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                trenchColumns->felsicThicknessMeters[cellIndex] = 0.0;
                if (grid.cellDirections[cellIndex].coordinateY > bestPolarY) {
                    bestPolarY = grid.cellDirections[cellIndex].coordinateY;
                    polarTrenchCell = cellIndex;
                }
            }
            const double thickElasticPlateMeters =
                75'000.0;                            // alpha ~ 155 km -> 3*sigma ~ 233 km > 2*dx_L6 (multi-ring)
            const double highSlabPullForce = 2.0e13; // Deliberately high so M_raw > M_p triggers collapse cap
            trenchColumns->slabPullForceNewtonsPerMeter[polarTrenchCell] = highSlabPullForce;
            trenchColumns->slabPullDirectionEast[polarTrenchCell] = 0.0;
            trenchColumns->slabPullDirectionNorth[polarTrenchCell] = 1.0;

            columnFlexure::TrenchFlexuralLoadWorkspace stencilWorkspace{};
            std::vector<double> trenchDownwardForce(cellCount, 0.0);
            columnFlexure::accumulateResolutionIndependentTrenchLoad(
                *trenchColumns, grid, *compactGeometry, polarTrenchCell, thickElasticPlateMeters, gravity, planetRadius,
                stencilWorkspace, trenchDownwardForce);

            const double cellWidth = std::sqrt(grid.cellAreasSquareMeters[polarTrenchCell]);
            const double expectedTotalShearNewtons =
                columnFlexure::trenchVerticalToHorizontalSlabForceRatio * highSlabPullForce * cellWidth;
            const double expectedPlasticMomentNewtonMeters =
                0.25 * columnFlexure::trenchPlasticBendingYieldStressPascals * thickElasticPlateMeters *
                thickElasticPlateMeters * cellWidth;

            double sumForceNewtons = 0.0;
            double sumFirstMomentNewtonMeters = 0.0;
            std::size_t multiRingEntries = 0U;
            for (const auto& entry : stencilWorkspace.stencilEntries) {
                const double forceOnCell = trenchDownwardForce[entry.cellIndex];
                sumForceNewtons += forceOnCell;
                sumFirstMomentNewtonMeters += -forceOnCell * entry.seawardDistanceMeters;
                if (entry.geodesicDistanceSquaredMeters > 1.5 * cellWidth * cellWidth) {
                    ++multiRingEntries;
                }
            }
            // Note: shear weights also have a positive mean seaward offset s_shear; subtracting shear first moment
            // isolates the exact plastic-capped bending moment dipole contribution.
            double shearWeightSum = 0.0;
            double shearFirstMomentMeters = 0.0;
            for (std::size_t entryIndex = 0U; entryIndex < stencilWorkspace.stencilEntries.size(); ++entryIndex) {
                shearWeightSum += stencilWorkspace.stencilShearWeights[entryIndex];
                shearFirstMomentMeters += stencilWorkspace.stencilShearWeights[entryIndex] *
                                          stencilWorkspace.stencilEntries[entryIndex].seawardDistanceMeters;
            }
            const double shearContributionFirstMoment =
                -(expectedTotalShearNewtons * (shearFirstMomentMeters / std::max(shearWeightSum, 1.0e-30)));
            const double isolatedDipoleMomentNewtonMeters = sumFirstMomentNewtonMeters - shearContributionFirstMoment;

            if (currentTest.verbose) {
                std::printf("  [polar trench stencil] entries=%zu, multiRing=%zu, cellWidth=%.1f km\n",
                            stencilWorkspace.stencilEntries.size(), multiRingEntries, cellWidth * 1.0e-3);
            }
            requireSimulationCondition(failures, stencilWorkspace.stencilEntries.size() >= 5U && multiRingEntries >= 2U,
                                       "L6 thick-plate trench stencil exercises multi-ring geodesic BFS");
            requireSimulationNear(failures, "Polar trench stencil conserves exact total shear (zero dipole net force)",
                                  sumForceNewtons, expectedTotalShearNewtons, expectedTotalShearNewtons * 1.0e-12, "N");
            requireSimulationNear(failures,
                                  "Polar trench bending dipole realizes exact Goetze-Evans / McNutt-Menard plastic "
                                  "collapse moment cap M_p = 0.25*sigma_y*T_e^2",
                                  isolatedDipoleMomentNewtonMeters, expectedPlasticMomentNewtonMeters,
                                  expectedPlasticMomentNewtonMeters * 1.0e-12, "N*m");
        }
    }

    // 2. Single-row 1-cell-wide subduction trench cross-sectional area conservation across L4 / L5 / L6.
    std::array<double, 3> trenchDepthByLevel{};
    std::array<double, 3> cellSpacingByLevel{};
    constexpr std::array<std::uint32_t, 3> testedLevels{4U, 5U, 6U};
    for (std::size_t levelIndex = 0U; levelIndex < testedLevels.size(); ++levelIndex) {
        planetColumns::PlanetParameters parameters{};
        parameters.subdivisionLevel = testedLevels[levelIndex];
        parameters.seed = 0U;
        parameters.enableAtmosphere = false;
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        requireSimulationCondition(failures, columns.has_value(), "Trench convergence fixture initializes");
        if (!columns) {
            return;
        }
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            setUniformThermalColumn(*columns, cellIndex, 270.0, 1660.0, 90'000.0, 7'000.0, 0.0, 0.0);
            columns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] =
                7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
            columns->brittleDamage[cellIndex] = 0.0;
            columns->slabPullForceNewtonsPerMeter[cellIndex] = 0.0;
            columns->slabPullDirectionEast[cellIndex] = 0.0;
            columns->slabPullDirectionNorth[cellIndex] = 0.0;
        }
        for (const auto& edge : grid.edges) {
            const std::uint32_t first = edge.firstCellIndex;
            const std::uint32_t second = edge.secondCellIndex;
            const double firstCoordinateY = grid.cellDirections[first].coordinateY;
            const double secondCoordinateY = grid.cellDirections[second].coordinateY;
            if ((firstCoordinateY >= 0.0) != (secondCoordinateY >= 0.0)) {
                const std::uint32_t northernCell = firstCoordinateY >= 0.0 ? first : second;
                if (grid.cellDirections[northernCell].coordinateX > 0.70) {
                    columns->brittleDamage[northernCell] = 0.99;
                    columns->slabPullForceNewtonsPerMeter[northernCell] = 2.0e12;
                    columns->slabPullDirectionNorth[northernCell] = 1.0;
                }
            }
        }
        planetColumns::computeColumnIsostasy(*columns);
        const time::PhysicalInterval zeroInterval{.beginSeconds = time::ExactSeconds{0},
                                                  .durationSeconds = time::ExactSeconds{0}};
        auto flexureResult = columnFlexure::evolveColumnFlexure(*columns, zeroInterval, {}, &workQueue);
        requireSimulationCondition(failures, flexureResult.has_value(), "Single-row trench flexure solves cleanly");
        if (!flexureResult) {
            return;
        }
        trenchDepthByLevel[levelIndex] = flexureResult->minimumFlexuralDeflectionMeters;
        cellSpacingByLevel[levelIndex] = std::sqrt(4.0 * std::numbers::pi * grid.planetRadiusMeters *
                                                   grid.planetRadiusMeters / static_cast<double>(grid.totalCellCount));
    }
    const double levelFourDepth = std::abs(trenchDepthByLevel[0]);
    const double levelFiveDepth = std::abs(trenchDepthByLevel[1]);
    const double levelSixDepth = std::abs(trenchDepthByLevel[2]);
    const double levelFourArea = levelFourDepth * cellSpacingByLevel[0];
    const double levelFiveArea = levelFiveDepth * cellSpacingByLevel[1];
    const double levelSixArea = levelSixDepth * cellSpacingByLevel[2];
    if (currentTest.verbose) {
        std::printf("  [trench convergence] L4=%.1f m (A=%.3e), L5=%.1f m (A=%.3e), L6=%.1f m (A=%.3e)\n",
                    levelFourDepth, levelFourArea, levelFiveDepth, levelFiveArea, levelSixDepth, levelSixArea);
    }
    requireSimulationCondition(
        failures,
        levelFourDepth > 150.0 && levelSixDepth < 5.0 * levelFourDepth &&
            std::abs(levelSixArea - levelFiveArea) / std::max(levelSixArea, 1.0) < 0.10 &&
            std::abs(levelSixArea - levelFourArea) / std::max(levelSixArea, 1.0) < 0.15,
        "Resolution-independent trench shear & plastic moment cap preserve trench cross-sectional area across "
        "L4/L5/L6 without O(1/dx^2) dipole divergence");

    // 3. Scale-free liquid-water planetary hydration: dry supercritical Venus, frozen ice-cap Mars, monotonic cooling
    //    column on wet Earth (no 647 -> 587 K 2.5x inversion), hot-orogen keel immunity, and flexure idempotence.
    planetColumns::PlanetParameters atmosphereParameters{};
    atmosphereParameters.subdivisionLevel = 3U;
    atmosphereParameters.enableAtmosphere = true;
    auto planetaryColumns = planetEvolution::initializePlanetColumns(atmosphereParameters);
    requireSimulationCondition(failures, planetaryColumns.has_value(),
                               "Planetary flexure hydration fixture initializes");
    if (planetaryColumns) {
        // 3a. Supercritical dry Venus (735 K).
        planetaryColumns->atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
        planetaryColumns->atmosphere.atmosphericWaterVaporMassKilograms = 1.0e14;
        setUniformThermalColumn(*planetaryColumns, 0U, 735.0, 1650.0, 100'000.0, 7'000.0, 0.0, 0.0);
        const double dryVenusElasticThickness =
            columnFlexure::computeEffectiveElasticThicknessMeters(*planetaryColumns, 0U, 735.0);
        requireSimulationCondition(failures, dryVenusElasticThickness > 20'000.0 && dryVenusElasticThickness < 32'000.0,
                                   "Dry supercritical 735 K Venus lithosphere retains 20-32 km anhydrous T_e");

        // 3b. Cold frozen-polar-cap Mars (210 K, 5e18 kg ice) stays strictly anhydrous (973.15 K core).
        planetColumns::PlanetParameters marsParameters{};
        marsParameters.subdivisionLevel = 3U;
        marsParameters.totalMassKilograms = 6.417e23;
        marsParameters.referenceRadiusMeters = 3'389'500.0;
        marsParameters.surfaceGravityMetersPerSecondSquared = 3.721;
        marsParameters.enableAtmosphere = true;
        auto marsColumns = planetEvolution::initializePlanetColumns(marsParameters);
        requireSimulationCondition(failures, marsColumns.has_value(), "Mars frozen-ice flexure fixture initializes");
        if (marsColumns) {
            marsColumns->atmosphere.condensedSurfaceWaterMassKilograms = 5.0e18;
            marsColumns->atmosphere.atmosphericWaterVaporMassKilograms = 1.0e12;
            setUniformThermalColumn(*marsColumns, 0U, 210.0, 1600.0, 120'000.0, 20'000.0, 0.0, 0.0);
            const double marsHydration = columnFlexure::computePlanetarySurfaceHydrationFraction(*marsColumns, 210.0);
            const double marsElasticThickness =
                columnFlexure::computeEffectiveElasticThicknessMeters(*marsColumns, 0U, 210.0);
            const double expectedDryMarsElasticThickness = 120'000.0 * ((973.15 - 210.0) / (1600.0 - 210.0));
            requireSimulationCondition(failures, marsHydration == 0.0,
                                       "Frozen 210 K Mars polar ice caps evaluate to exact 0.0 liquid hydration");
            requireSimulationNear(failures, "Frozen Mars tracks dry 973.15 K olivine elastic core",
                                  marsElasticThickness, expectedDryMarsElasticThickness, 1.0, "m");
        }

        // 3c. Cooling isolated volcanic column (647 K -> 587 K) on wet Earth (planetary mean 288 K) increases T_e
        //     monotonically without spurious local-temperature inversion.
        planetaryColumns->atmosphere.condensedSurfaceWaterMassKilograms = 1.4e21;
        planetaryColumns->atmosphere.atmosphericWaterVaporMassKilograms = 1.3e16;
        setUniformThermalColumn(*planetaryColumns, 0U, 647.1, 1650.0, 100'000.0, 7'000.0, 0.0, 0.0);
        const double hotterColumnElasticThickness =
            columnFlexure::computeEffectiveElasticThicknessMeters(*planetaryColumns, 0U, 288.0);
        setUniformThermalColumn(*planetaryColumns, 0U, 587.1, 1650.0, 100'000.0, 7'000.0, 0.0, 0.0);
        const double coolerColumnElasticThickness =
            columnFlexure::computeEffectiveElasticThicknessMeters(*planetaryColumns, 0U, 288.0);
        requireSimulationCondition(
            failures, coolerColumnElasticThickness > hotterColumnElasticThickness,
            "Cooling local volcanic column from 647 K to 587 K on wet Earth increases T_e monotonically");

        // 3d. Hot continental orogen sitting on thick basalt + keel has zero oceanic-keel phantom pollution.
        planetaryColumns->parameters.enableAtmosphere = false;
        setUniformThermalColumn(*planetaryColumns, 1U, 288.0, 1660.0, 80'000.0, 20'000.0, 55'000.0, 120'000.0);
        const double hotOrogenElasticThickness =
            columnFlexure::computeEffectiveElasticThicknessMeters(*planetaryColumns, 1U);
        requireSimulationCondition(failures,
                                   hotOrogenElasticThickness > 6'000.0 && hotOrogenElasticThickness < 22'000.0,
                                   "Hot thickened orogen T_e stays decoupled without oceanic-keel phantom pollution");

        // 3e. Idempotence: repeated zero-duration evolveColumnFlexure calls leave elevationMeters invariant.
        planetaryColumns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[0U] = 0.0;
        planetColumns::computeColumnIsostasy(*planetaryColumns);
        const time::PhysicalInterval zeroInterval{.beginSeconds = time::ExactSeconds{0},
                                                  .durationSeconds = time::ExactSeconds{0}};
        auto firstCall = columnFlexure::evolveColumnFlexure(*planetaryColumns, zeroInterval, {}, &workQueue);
        const std::vector<double> firstElevations = planetaryColumns->elevationMeters;
        auto secondCall = columnFlexure::evolveColumnFlexure(*planetaryColumns, zeroInterval, {}, &workQueue);
        requireSimulationCondition(failures, firstCall.has_value() && secondCall.has_value(),
                                   "Repeated zero-duration flexure steps succeed");
        double maximumElevationDrift = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < planetaryColumns->columnCount(); ++cellIndex) {
            maximumElevationDrift =
                std::max(maximumElevationDrift,
                         std::abs(planetaryColumns->elevationMeters[cellIndex] - firstElevations[cellIndex]));
        }
        requireSimulationNear(failures, "evolveColumnFlexure is strictly idempotent on elevationMeters",
                              maximumElevationDrift, 0.0, 1.0e-12, "m");
    }

    // 4. Local shallow-shell diagonal membrane approximation k_mem = E_eff * T_e / R^2 on Moon at l = 4 (where
    //    shallow-shell agrees with exact Turcotte et al. 1981 Eq. 11 to within ~7% membrane stiffness / ~2%
    //    admittance).
    planetColumns::PlanetParameters lunarParameters{};
    lunarParameters.subdivisionLevel = 4U;
    lunarParameters.totalMassKilograms = 7.342e22;
    lunarParameters.surfaceGravityMetersPerSecondSquared = 1.625;
    lunarParameters.referenceRadiusMeters = 1'737'400.0;
    lunarParameters.enableAtmosphere = false;
    auto lunarColumns = planetEvolution::initializePlanetColumns(lunarParameters);
    requireSimulationCondition(failures, lunarColumns.has_value(), "Lunar membrane flexure fixture initializes");
    if (lunarColumns) {
        const auto& grid = *lunarColumns->grid;
        const std::uint32_t cellCount = grid.totalCellCount;
        const double elasticThickness = 40'000.0;
        const double rigidity = columnFlexure::computeIntactFlexuralRigidityNewtonMeters(elasticThickness);
        const double membraneStiffness = columnFlexure::computeSphericalMembraneStiffnessNewtonsPerCubicMeter(
            elasticThickness, 0.0, grid.planetRadiusMeters);
        const double foundationStiffness = planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
                                           lunarParameters.surfaceGravityMetersPerSecondSquared;
        std::vector<double> rigidityField(cellCount, rigidity);
        std::vector<double> membraneField(cellCount, membraneStiffness);
        std::vector<double> rightHandSide(cellCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            // Legendre harmonic P_4(y) = (35*y^4 - 30*y^2 + 3) / 8 (lambda = l*(l+1) = 20).
            const double coordinateY = grid.cellDirections[cellIndex].coordinateY;
            const double squaredY = coordinateY * coordinateY;
            const double legendreFour = 0.125 * (35.0 * squaredY * squaredY - 30.0 * squaredY + 3.0);
            rightHandSide[cellIndex] = 1.0e7 * legendreFour * grid.cellAreasSquareMeters[cellIndex];
        }
        std::vector<double> deflectionWithoutMembrane(cellCount, 0.0);
        std::vector<double> deflectionWithMembrane(cellCount, 0.0);
        columnFlexure::SphericalFlexureWorkspace workspace{};
        (void)columnFlexure::solveSphericalElasticFlexure(grid, rigidityField, foundationStiffness, rightHandSide,
                                                          deflectionWithoutMembrane, workspace, 240U, 1.0e-8,
                                                          &workQueue, false);
        (void)columnFlexure::solveSphericalElasticFlexure(grid, rigidityField, foundationStiffness, rightHandSide,
                                                          deflectionWithMembrane, workspace, 240U, 1.0e-8, &workQueue,
                                                          false, membraneField);
        double peakWithoutMembrane = 0.0;
        double peakWithMembrane = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            peakWithoutMembrane = std::max(peakWithoutMembrane, std::abs(deflectionWithoutMembrane[cellIndex]));
            peakWithMembrane = std::max(peakWithMembrane, std::abs(deflectionWithMembrane[cellIndex]));
        }
        const double measuredRatio = peakWithMembrane / std::max(peakWithoutMembrane, 1.0e-30);
        const double radius = grid.planetRadiusMeters;
        const double eigenvalue = 20.0 / (radius * radius); // l*(l+1) / R^2 for l = 4
        const double bendingStiffness = rigidity * eigenvalue * eigenvalue;
        const double shallowShellAnalyticalRatio =
            (foundationStiffness + bendingStiffness) / (foundationStiffness + bendingStiffness + membraneStiffness);
        const double turcotteExactMembraneFactor = (20.0 - 2.0) / (20.0 - (1.0 - columnFlexure::flexurePoissonRatio));
        const double turcotteExactRatio =
            (foundationStiffness + bendingStiffness) /
            (foundationStiffness + bendingStiffness + turcotteExactMembraneFactor * membraneStiffness);
        if (currentTest.verbose) {
            std::printf(
                "  [lunar membrane l=4] without=%.2f m, with=%.2f m, ratio=%.4f (shallow=%.4f, Turcotte=%.4f)\n",
                peakWithoutMembrane, peakWithMembrane, measuredRatio, shallowShellAnalyticalRatio, turcotteExactRatio);
        }
        requireSimulationNear(failures, "Lunar l=4 shallow-shell membrane operator matches analytical admittance",
                              measuredRatio, shallowShellAnalyticalRatio, 0.005, "dimensionless");
        requireSimulationNear(failures,
                              "Lunar l=4 shallow-shell approximation agrees with exact Turcotte et al. (1981)",
                              measuredRatio, turcotteExactRatio, 0.02, "dimensionless");
    }
}

void runTectonicsAndMagmatismAuditChecks(int& failures, core::WorkQueue& workQueue) {
    // 1. Exact plume lithospheric GPE, sub-Moho keel consistency (H_crust >= H_L), and exact 1D Dirichlet sub-Moho
    //    olivine geotherm in computeContinentalLithosphereSupportForThicknesses.
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 3U;
    parameters.seed = 0U;
    parameters.enableAtmosphere = false;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Tectonics audit L3 fixture initializes");
    if (!columns) {
        return;
    }

    setUniformThermalColumn(*columns, 0U, 285.0, 1760.0, 60'000.0, 7'000.0, 0.0, 0.0);
    const double referenceMantleTemperature = 1660.0;
    const auto gpeComponents =
        planetColumns::computeColumnLithosphericGpeComponents(*columns, 0U, referenceMantleTemperature);
    const double expectedPlumeGpe =
        planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
        planetColumns::mantleThermalExpansionCoefficientPerKelvin * (1760.0 - referenceMantleTemperature) *
        columns->parameters.surfaceGravityMetersPerSecondSquared *
        (planetColumns::isostaticCompensationDepthMeters * 60'000.0 - 0.5 * 60'000.0 * 60'000.0);
    requireSimulationNear(failures, "Exact lithospheric plume GPE integral (Z_c*H_L - 0.5*H_L^2)",
                          gpeComponents.plumeGpeNewtonsPerMeter, expectedPlumeGpe, expectedPlumeGpe * 1.0e-12, "N/m");

    // Sub-Moho keel consistency: when H_crust >= H_L, effective sub-Moho keel is exact 0 in BOTH ColumnIsostasy.hpp
    // and ColumnIsostasy.cpp (zero phantom keel uplift above the Moho).
    setUniformThermalColumn(*columns, 1U, 285.0, 1660.0, 55'000.0, 7'000.0, 55'000.0, 0.0);
    planetColumns::computeColumnIsostasy(*columns);
    const double elevationWithoutKeel = columns->elevationMeters[1U];
    const auto gpeWithoutKeel = planetColumns::computeColumnLithosphericGpeComponents(*columns, 1U, 1660.0);
    columns->cratonicKeelThicknessMeters[1U] = 140'000.0;
    planetColumns::computeColumnIsostasy(*columns);
    const double elevationWithBlockedKeel = columns->elevationMeters[1U];
    const auto gpeWithBlockedKeel = planetColumns::computeColumnLithosphericGpeComponents(*columns, 1U, 1660.0);
    requireSimulationNear(failures, "ColumnIsostasy.cpp enforces zero sub-Moho keel uplift when H_crust >= H_L",
                          elevationWithBlockedKeel, elevationWithoutKeel, 1.0e-12, "m");
    requireSimulationNear(failures, "ColumnIsostasy.hpp enforces zero sub-Moho keel GPE when H_crust >= H_L",
                          gpeWithBlockedKeel.crustAndLidGpeNewtonsPerMeter,
                          gpeWithoutKeel.crustAndLidGpeNewtonsPerMeter, 1.0e-6, "N/m");

    // Exact closed-form 1D Dirichlet sub-Moho geotherm check for computeContinentalLithosphereSupportForThicknesses
    // under unified lithosphere geometry (H_L = 220 km enclosing 42 km crust + 120 km sub-Moho keel) and live
    // time-dependent felsic radiogenic heat production from felsicEquationOfState.radiogenicIsotopes.
    setUniformThermalColumn(*columns, 2U, 285.0, 1650.0, 220'000.0, 7'000.0, 35'000.0, 120'000.0);
    const double supportMeasured = planetColumns::computeContinentalLithosphereSupportNewtonsPerMeter(*columns, 2U);
    const auto crustSupportOnly = planetColumns::computeContinentalBrittleSupport(*columns, 2U);
    const double thermalLid = 220'000.0;
    const double mohoDepth = 42'000.0;
    const double mohoFraction = mohoDepth / thermalLid;
    const double radiogenicHeatProduction = planetColumns::computeFelsicRadiogenicHeatProductionWattsPerCubicMeter();
    const double mohoTemperature =
        285.0 + mohoFraction * (1650.0 - 285.0) +
        ((radiogenicHeatProduction * 35'000.0 * 35'000.0) /
         (2.0 * thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin)) *
            (1.0 - mohoFraction);
    const double exactSubMohoGradient = (1650.0 - mohoTemperature) / (thermalLid - mohoDepth);
    const double exactSubMohoThickness = (973.0 - mohoTemperature) / exactSubMohoGradient;
    const double midpointDepth = mohoDepth + 0.5 * exactSubMohoThickness;
    const double expectedSubMohoStress =
        std::min(0.6794 * planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
                     columns->parameters.surfaceGravityMetersPerSecondSquared * midpointDepth,
                 300.0e6);
    const double expectedTotalSupport =
        crustSupportOnly.integratedSupportForceNewtonsPerMeter + expectedSubMohoStress * exactSubMohoThickness;
    requireSimulationNear(failures, "Exact 1D Dirichlet sub-Moho olivine geotherm support force", supportMeasured,
                          expectedTotalSupport, expectedTotalSupport * 1.0e-12, "N/m");

    // 2. Decompression melt fertility ceiling, cold passive ridge basalt == 0, zero-basalt TTG == 0, and hot arc
    //    enthalpy conservation.
    const double coldMeltMeters = columnTectonics::computeAdiabaticDecompressionMeltMeters(
        1000.0, 10'000.0, 7'000.0, 0.0, columns->parameters.surfaceGravityMetersPerSecondSquared);
    const double extremePlumeMeltMeters = columnTectonics::computeAdiabaticDecompressionMeltMeters(
        2200.0, 6'000.0, 0.0, 0.0, columns->parameters.surfaceGravityMetersPerSecondSquared);
    const double maximumPhysicalColumnDepthMeters =
        columnTectonics::decompressionMeltMaximumPressurePascals /
        (thermodynamics::forsteriteEquationOfState.referenceDensityKilogramsPerCubicMeter *
         columns->parameters.surfaceGravityMetersPerSecondSquared);
    const double fertilityCeilingMeltMeters = columnTectonics::maximumMantleBasaltMeltFertilityFraction *
                                              std::max(0.0, maximumPhysicalColumnDepthMeters - 6'000.0) *
                                              (planetColumns::referenceMantleDensityKilogramsPerCubicMeter /
                                               planetColumns::referenceBasaltDensityKilogramsPerCubicMeter);
    requireSimulationCondition(failures, coldMeltMeters == 0.0,
                               "Sub-solidus 1000 K mantle yields exact zero decompression melt");
    requireSimulationCondition(
        failures, extremePlumeMeltMeters > 5'000.0 && extremePlumeMeltMeters <= fertilityCeilingMeltMeters + 1.0,
        "Decompression melt respects Stolper 3.5 GPa neutral-buoyancy depth and F <= 0.22 fertility bound");

    columnTectonics::CrustalDifferentiationWorkspace differentiationWorkspace{};
    for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
        setUniformThermalColumn(*columns, cellIndex, 250.0, 1000.0, 6'000.0, 0.0, 0.0, 0.0);
    }
    planetColumns::computeColumnIsostasy(*columns);
    columnTectonics::ColumnTectonicsStepSummary coldSummary{};
    columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.5, 0.0, differentiationWorkspace, coldSummary,
                                                        &workQueue, nullptr, 0.0, 0.5);
    requireSimulationCondition(failures, coldSummary.ridgeBasaltEmplacedKilograms == 0.0,
                               "Sub-solidus 1000 K passive ridge emplaces exact zero basalt");

    for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
        setUniformThermalColumn(*columns, cellIndex, 285.0, 1950.0, 75'000.0, 0.0, 0.0, 0.0);
        columns->lithosphereFabric[cellIndex] = 0.85;
    }
    columns->mantleTemperatureKelvin[0U] = 2030.0;
    columns->mantleInternalEnergyJoules[0U] =
        columns->mantleMassKilograms[0U] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(2030.0);
    planetColumns::computeColumnIsostasy(*columns);
    columnTectonics::ColumnTectonicsStepSummary ttgZeroBasaltSummary{};
    columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, 0.0, differentiationWorkspace,
                                                        ttgZeroBasaltSummary, &workQueue, nullptr, 0.25, 0.0);
    requireSimulationCondition(failures, ttgZeroBasaltSummary.archeanTtgFelsicProducedKilograms == 0.0,
                               "Zero basalt precursor yields exact zero Archean TTG differentiation");

    // Hot magmatic arc enthalpy check (refresh slabPullLoad explicitly so zero stale state carries over).
    for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
        const bool isTrench = (cellIndex == 0U);
        setUniformThermalColumn(*columns, cellIndex, 285.0, 1700.0, isTrench ? 95'000.0 : 75'000.0,
                                isTrench ? 15'000.0 : 7'000.0, isTrench ? 0.0 : 5'000.0, 0.0);
        columns->brittleDamage[cellIndex] = isTrench ? 0.90 : 0.0;
        columns->slabPullLoadKilogramsPerSquareMeter[cellIndex] =
            columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*columns, cellIndex);
    }
    planetColumns::computeColumnIsostasy(*columns);
    const auto preArcBalance = planetColumns::computePlanetColumnBalance(*columns);
    const double neighborZeroPreTemperature = columns->crustTemperatureKelvin[columns->grid->edges[0U].secondCellIndex];
    columnTectonics::ColumnTectonicsStepSummary arcSummary{};
    columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, 0.5, differentiationWorkspace, arcSummary,
                                                        &workQueue, nullptr, 0.0, 0.0);
    const auto postArcBalance = planetColumns::computePlanetColumnBalance(*columns);
    const double arcEnergyDrift =
        std::abs(postArcBalance.totalInternalEnergyJoules - preArcBalance.totalInternalEnergyJoules) /
        std::max(std::abs(preArcBalance.totalInternalEnergyJoules), 1.0);
    double maximumOverridingCrustTemperatureGain = 0.0;
    const auto& arcGrid = *columns->grid;
    const std::uint8_t trenchNeighbors = arcGrid.cellPolygonVertexCounts[0U];
    for (std::uint8_t slot = 0U; slot < trenchNeighbors; ++slot) {
        const std::uint32_t edgeIndex = arcGrid.cellIncidentEdgeIndices[0U][slot];
        const auto& edge = arcGrid.edges[edgeIndex];
        const std::uint32_t neighborCell = (edge.firstCellIndex == 0U) ? edge.secondCellIndex : edge.firstCellIndex;
        maximumOverridingCrustTemperatureGain =
            std::max(maximumOverridingCrustTemperatureGain,
                     columns->crustTemperatureKelvin[neighborCell] - neighborZeroPreTemperature);
    }
    if (currentTest.verbose) {
        std::printf("  [hot arc enthalpy] arcMass=%.3e kg, dT_crust=%+.2f K, energyDrift=%.3e\n",
                    arcSummary.arcFelsicProducedKilograms, maximumOverridingCrustTemperatureGain, arcEnergyDrift);
    }
    requireSimulationCondition(
        failures,
        arcSummary.arcFelsicProducedKilograms > 0.0 && maximumOverridingCrustTemperatureGain > 2.0 &&
            arcEnergyDrift < 1.0e-13,
        "Overriding-plate magmatic arc emplacement warms arc crust from mantle-wedge enthalpy with < 1e-13 energy "
        "conservation");

    // 3. Coarse 40 Myr direct evolveColumnTectonics call: dynamic subcycle budget keeps every subcycle <= 2 Myr
    //    without cliff overshoot or conservation drift.
    auto coarseColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, coarseColumns.has_value(), "Coarse 40 Myr tectonics fixture initializes");
    if (coarseColumns) {
        const auto& grid = *coarseColumns->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < coarseColumns->columnCount(); ++cellIndex) {
            const bool insideArc = grid.cellDirections[cellIndex].coordinateX > 0.72;
            setUniformThermalColumn(*coarseColumns, cellIndex, 270.0, 1620.0, 65'000.0, 7'000.0,
                                    insideArc ? 45'000.0 : 0.0, insideArc ? 80'000.0 : 0.0);
            coarseColumns->brittleDamage[cellIndex] = 0.90;
        }
        planetColumns::computeColumnIsostasy(*coarseColumns);
        const auto coarseInitialBalance = planetColumns::computePlanetColumnBalance(*coarseColumns);
        const time::PhysicalInterval fortyMillionYearInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(40.0e6 * chronology::secondsPerJulianYear)},
        };
        auto coarseResult =
            columnTectonics::evolveColumnTectonics(*coarseColumns, fortyMillionYearInterval, {}, &workQueue);
        requireSimulationCondition(failures, coarseResult.has_value(), "Coarse 40 Myr direct tectonic step succeeds");
        if (coarseResult) {
            const auto coarseFinalBalance = planetColumns::computePlanetColumnBalance(*coarseColumns);
            const double massDrift =
                std::abs(coarseFinalBalance.totalMassKilograms - coarseInitialBalance.totalMassKilograms) /
                std::max(coarseInitialBalance.totalMassKilograms, 1.0);
            const double energyDrift = std::abs(coarseFinalBalance.totalInternalEnergyJoules -
                                                coarseInitialBalance.totalInternalEnergyJoules) /
                                       std::max(std::abs(coarseInitialBalance.totalInternalEnergyJoules), 1.0);
            double peakFelsicMeters = 0.0;
            for (const double felsic : coarseColumns->felsicThicknessMeters) {
                peakFelsicMeters = std::max(peakFelsicMeters, felsic);
            }
            requireSimulationCondition(
                failures,
                coarseResult->advectionSubsteps >= 20U && peakFelsicMeters < 46'500.0 && massDrift < 1.0e-13 &&
                    energyDrift < 1.0e-13,
                "Coarse 40 Myr tectonic step maintains <= 2 Myr L-stable subcycles with exact mass/energy closure");
        }
    }

    // 4. Dry supercritical Venus yield stiffening vs wet Earth under identical mantle convective driving force.
    planetColumns::PlanetParameters wetParameters{};
    wetParameters.subdivisionLevel = 3U;
    wetParameters.seed = 42ULL;
    wetParameters.enableAtmosphere = true;
    auto wetEarth = planetEvolution::initializePlanetColumns(wetParameters);
    auto dryVenus = planetEvolution::initializePlanetColumns(wetParameters);
    requireSimulationCondition(failures, wetEarth.has_value() && dryVenus.has_value(),
                               "Wet Earth vs dry Venus plate fixtures initialize");
    if (wetEarth && dryVenus) {
        wetEarth->atmosphere.condensedSurfaceWaterMassKilograms = 1.4e21;
        dryVenus->atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
        dryVenus->atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
        dryVenus->atmosphere.mantleWaterMassKilograms = 0.0;
        const auto& grid = *wetEarth->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < wetEarth->columnCount(); ++cellIndex) {
            const double coordinateX = grid.cellDirections[cellIndex].coordinateX;
            setUniformThermalColumn(*wetEarth, cellIndex, 288.0, 1650.0 + 120.0 * coordinateX, 85'000.0, 7'000.0, 0.0,
                                    0.0);
            setUniformThermalColumn(*dryVenus, cellIndex, 735.0, 1650.0 + 120.0 * coordinateX, 85'000.0, 7'000.0, 0.0,
                                    0.0);
            const double mantleVelocity = 0.08 / chronology::secondsPerJulianYear;
            wetEarth->mantleVelocityEastMetersPerSecond[cellIndex] = mantleVelocity * coordinateX;
            dryVenus->mantleVelocityEastMetersPerSecond[cellIndex] = mantleVelocity * coordinateX;
        }
        planetColumns::computeColumnIsostasy(*wetEarth);
        planetColumns::computeColumnIsostasy(*dryVenus);
        std::vector<core::Vector3Double> zeroSlabForces(wetEarth->columnCount(), core::Vector3Double{});
        const auto wetVelocity = columnTectonics::solveThinViscousSheetPlateVelocity(
            *wetEarth, zeroSlabForces, 1.0e6 * chronology::secondsPerJulianYear, &workQueue);
        const auto dryVelocity = columnTectonics::solveThinViscousSheetPlateVelocity(
            *dryVenus, zeroSlabForces, 1.0e6 * chronology::secondsPerJulianYear, &workQueue);
        if (currentTest.verbose) {
            std::printf("  [wetEarth vs dryVenus] wetMax=%.3e m/s dryMax=%.3e m/s ratio=%.2f\n",
                        wetVelocity.maximumPlateSpeedMetersPerSecond, dryVelocity.maximumPlateSpeedMetersPerSecond,
                        wetVelocity.maximumPlateSpeedMetersPerSecond /
                            std::max(dryVelocity.maximumPlateSpeedMetersPerSecond, 1.0e-30));
        }
        requireSimulationCondition(
            failures, wetVelocity.maximumPlateSpeedMetersPerSecond > 1.5 * dryVelocity.maximumPlateSpeedMetersPerSecond,
            "Dry supercritical Venus lithosphere resists yielding far more strongly than hydrated Earth lithosphere");
    }

    // 5. Vacuum zero denudation, C^1 continuity of Bird spreading across P -> 0+, and conserved keel transport.
    auto spreadColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, spreadColumns.has_value(), "Lower-crust spreading audit fixture initializes");
    if (spreadColumns) {
        const auto& grid = *spreadColumns->grid;
        const std::uint32_t cellCount = spreadColumns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const bool isPlateau = grid.cellDirections[cellIndex].coordinateX > 0.70;
            setUniformThermalColumn(*spreadColumns, cellIndex, 270.0, 1620.0, 95'000.0, 7'000.0,
                                    isPlateau ? 32'000.0 : 18'000.0, isPlateau ? 120'000.0 : 60'000.0);
        }
        planetColumns::computeColumnIsostasy(*spreadColumns);
        std::vector<double> rawSpread;
        std::vector<double> outgoing;
        std::vector<double> incoming;
        std::vector<double> felsicDelta(cellCount, 0.0);
        std::vector<double> mantleDelta(cellCount, 0.0);
        std::vector<double> crustEnergyDelta(cellCount, 0.0);
        std::vector<double> mantleEnergyDelta(cellCount, 0.0);
        std::vector<double> keelVolumeDelta(cellCount, 0.0);
        columnTectonics::accumulateLowerCrustalSpreadingFluxes(*spreadColumns, 5.0e6 * chronology::secondsPerJulianYear,
                                                               rawSpread, outgoing, incoming, felsicDelta, mantleDelta,
                                                               crustEnergyDelta, mantleEnergyDelta, keelVolumeDelta);
        double maximumVacuumDenudationDelta = 0.0;
        for (const double delta : felsicDelta) {
            maximumVacuumDenudationDelta = std::max(maximumVacuumDenudationDelta, std::abs(delta));
        }
        requireSimulationCondition(failures, maximumVacuumDenudationDelta == 0.0,
                                   "Vacuum planet suppresses subaerial base-level denudation identically to zero");

        // Hot 56 km orogen: Bird spreading must be strictly continuous across P = 0 vs P = 1e-6 Pa and conserve keel.
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const bool isOrogen = grid.cellDirections[cellIndex].coordinateX > 0.70;
            setUniformThermalColumn(*spreadColumns, cellIndex, 285.0, 1680.0, 70'000.0, 7'000.0,
                                    isOrogen ? 56'000.0 : 20'000.0, isOrogen ? 100'000.0 : 40'000.0);
        }
        spreadColumns->parameters.enableAtmosphere = true;
        spreadColumns->atmosphere.surfacePressurePascals = 0.0;
        planetColumns::computeColumnIsostasy(*spreadColumns);
        std::fill(felsicDelta.begin(), felsicDelta.end(), 0.0);
        std::fill(mantleDelta.begin(), mantleDelta.end(), 0.0);
        std::fill(crustEnergyDelta.begin(), crustEnergyDelta.end(), 0.0);
        std::fill(mantleEnergyDelta.begin(), mantleEnergyDelta.end(), 0.0);
        std::fill(keelVolumeDelta.begin(), keelVolumeDelta.end(), 0.0);
        columnTectonics::accumulateLowerCrustalSpreadingFluxes(*spreadColumns, 5.0e6 * chronology::secondsPerJulianYear,
                                                               rawSpread, outgoing, incoming, felsicDelta, mantleDelta,
                                                               crustEnergyDelta, mantleEnergyDelta, keelVolumeDelta);
        const std::vector<double> vacuumFelsicDelta = felsicDelta;
        double totalKeelVolumeDelta = 0.0;
        double maximumAbsoluteKeelTransport = 0.0;
        for (const double delta : keelVolumeDelta) {
            totalKeelVolumeDelta += delta;
            maximumAbsoluteKeelTransport = std::max(maximumAbsoluteKeelTransport, std::abs(delta));
        }

        spreadColumns->atmosphere.surfacePressurePascals = 1.0e-6;
        std::fill(felsicDelta.begin(), felsicDelta.end(), 0.0);
        std::fill(mantleDelta.begin(), mantleDelta.end(), 0.0);
        std::fill(crustEnergyDelta.begin(), crustEnergyDelta.end(), 0.0);
        std::fill(mantleEnergyDelta.begin(), mantleEnergyDelta.end(), 0.0);
        std::fill(keelVolumeDelta.begin(), keelVolumeDelta.end(), 0.0);
        columnTectonics::accumulateLowerCrustalSpreadingFluxes(*spreadColumns, 5.0e6 * chronology::secondsPerJulianYear,
                                                               rawSpread, outgoing, incoming, felsicDelta, mantleDelta,
                                                               crustEnergyDelta, mantleEnergyDelta, keelVolumeDelta);
        double maximumPressureJumpFraction = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double referenceMagnitude = std::abs(vacuumFelsicDelta[cellIndex]);
            if (referenceMagnitude > 1.0) {
                maximumPressureJumpFraction =
                    std::max(maximumPressureJumpFraction,
                             std::abs(felsicDelta[cellIndex] - vacuumFelsicDelta[cellIndex]) / referenceMagnitude);
            }
        }
        requireSimulationCondition(failures, maximumPressureJumpFraction < 1.0e-6,
                                   "Bird lower-crustal spreading flux is continuous across P_surface -> 0+");
        requireSimulationNear(failures, "Bird lower-crustal orogen spreading leaves sub-Moho cratonic keel untouched",
                              maximumAbsoluteKeelTransport, 0.0, 1.0e-12, "m^3");
        requireSimulationNear(failures, "Bird lower-crustal spreading conserves total cratonic keel volume",
                              totalKeelVolumeDelta, 0.0, 1.0e-12, "m^3");

        // 5b. Production AdvectCrustalColumns must execute the exact same Bird (1991) lower-crustal spreading law as
        //     accumulateLowerCrustalSpreadingFluxes with zero atmospheric denudation double-counting.
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const bool isPlateau = grid.cellDirections[cellIndex].coordinateX > 0.70;
            setUniformThermalColumn(*spreadColumns, cellIndex, 285.0, 1680.0, 75'000.0, 7'000.0,
                                    isPlateau ? 44'000.0 : 37'000.0, 20'000.0);
        }
        spreadColumns->parameters.enableAtmosphere = true;
        spreadColumns->atmosphere.surfacePressurePascals = 1.0e5;
        planetColumns::computeColumnIsostasy(*spreadColumns);
        const double substepDuration = 1.0e6 * chronology::secondsPerJulianYear;
        std::fill(felsicDelta.begin(), felsicDelta.end(), 0.0);
        std::fill(mantleDelta.begin(), mantleDelta.end(), 0.0);
        std::fill(crustEnergyDelta.begin(), crustEnergyDelta.end(), 0.0);
        std::fill(mantleEnergyDelta.begin(), mantleEnergyDelta.end(), 0.0);
        std::fill(keelVolumeDelta.begin(), keelVolumeDelta.end(), 0.0);
        columnTectonics::accumulateLowerCrustalSpreadingFluxes(*spreadColumns, substepDuration, rawSpread, outgoing,
                                                               incoming, felsicDelta, mantleDelta, crustEnergyDelta,
                                                               mantleEnergyDelta, keelVolumeDelta);

        auto productionColumns = *spreadColumns;
        const std::vector<double> initialFelsicMass = productionColumns.felsicMassKilograms;
        std::vector<double> zeroEdgeVelocities(productionColumns.edgeCount(), 0.0);
        columnTectonics::ColumnTectonicsStepSummary productionSummary{};
        columnTectonics::advectAndDifferentiateCrustalColumns(productionColumns, zeroEdgeVelocities, substepDuration,
                                                              1U, productionSummary, &workQueue);
        double maximumChannelParityDrift = 0.0;
        double maximumSpreadMagnitude = 0.0;
        double maximumInitialFelsicMass = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double productionDelta =
                productionColumns.felsicMassKilograms[cellIndex] - initialFelsicMass[cellIndex];
            maximumSpreadMagnitude = std::max(maximumSpreadMagnitude, std::abs(felsicDelta[cellIndex]));
            maximumInitialFelsicMass = std::max(maximumInitialFelsicMass, initialFelsicMass[cellIndex]);
            maximumChannelParityDrift =
                std::max(maximumChannelParityDrift, std::abs(productionDelta - felsicDelta[cellIndex]));
        }
        requireSimulationCondition(failures,
                                   columnTectonics::continentalDenudationDiffusivitySquareMetersPerSecond == 0.0 &&
                                       maximumSpreadMagnitude > 1.0e14,
                                   "Atmospheric 44 km vs 37 km hot orogen activates Bird lower-crustal spreading "
                                   "without isotropic denudation double-counting");
        requireSimulationNear(
            failures, "Production AdvectCrustalColumns matches SpreadLowerCrust exactly (zero 1-channel bypass)",
            maximumChannelParityDrift, 0.0,
            std::max(maximumSpreadMagnitude * 1.0e-12, maximumInitialFelsicMass * 1.0e-15), "kg");

        // 5c. Shared ColumnGeotherm.hpp includes basaltThickness in Moho fraction inside SpreadLowerCrust.hpp.
        auto basalColumns = *spreadColumns;
        basalColumns.parameters.enableAtmosphere = false;
        setUniformThermalColumn(basalColumns, 0U, 285.0, 1680.0, 100'000.0, 0.0, 48'000.0, 40'000.0);
        setUniformThermalColumn(basalColumns, 1U, 285.0, 1680.0, 100'000.0, 20'000.0, 48'000.0, 40'000.0);
        planetColumns::computeColumnIsostasy(basalColumns);
        const double basalGravity = basalColumns.parameters.surfaceGravityMetersPerSecondSquared;
        constexpr double basalFelsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        constexpr double basalMantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
        const double basalFelsicBuoyancyDensity =
            (basalMantleDensity - basalFelsicDensity) * (basalFelsicDensity / basalMantleDensity);
        const double basalFelsicFactor = 0.5 * basalGravity * basalFelsicBuoyancyDensity;
        const auto zeroBasaltProperties = columnTectonics::computeColumnLowerCrustSpreadingProperties(
            basalColumns, 0U, basalGravity, basalFelsicBuoyancyDensity, basalFelsicFactor);
        const auto thickBasaltProperties = columnTectonics::computeColumnLowerCrustSpreadingProperties(
            basalColumns, 1U, basalGravity, basalFelsicBuoyancyDensity, basalFelsicFactor);
        requireSimulationCondition(
            failures,
            thickBasaltProperties.lowerCrustDiffusivitySquareMetersPerSecond >
                zeroBasaltProperties.lowerCrustDiffusivitySquareMetersPerSecond * 1.5,
            "SpreadLowerCrust Moho geotherm accounts for basal basaltThickness via shared ColumnGeotherm.hpp");

        // 5e. Thin ductile channel (< 1000 m) near hot early-cooling BDT (T_Moho > 973 K, zero sub-Moho lid support)
        //     must never violate std::clamp(lo <= hi).
        setUniformThermalColumn(basalColumns, 2U, 617.0, 1600.0, 2'000.0, 0.0, 1'010.0, 0.0);
        planetColumns::computeColumnIsostasy(basalColumns);
        const auto thinDuctileProperties = columnTectonics::computeColumnLowerCrustSpreadingProperties(
            basalColumns, 2U, basalGravity, basalFelsicBuoyancyDensity, basalFelsicFactor);
        requireSimulationCondition(
            failures,
            std::isfinite(thinDuctileProperties.lowerCrustDiffusivitySquareMetersPerSecond) &&
                thinDuctileProperties.lowerCrustDiffusivitySquareMetersPerSecond > 0.0 &&
                thinDuctileProperties.lowerCrustExcessMeters > 0.0,
            "SpreadLowerCrust e-folding clamp remains valid and finite when ductileChannel < 1000 m");

        // 5d. Unified ColumnHydration.hpp: frozen 210 K Mars with polar ice + mantle water triggers BOTH dry
        //     973.15 K flexure core AND dry 3.5x tectonic yield stiffening.
        if (wetEarth && dryVenus) {
            auto frozenMars = *wetEarth;
            frozenMars.atmosphere.condensedSurfaceWaterMassKilograms = 5.0e18;
            frozenMars.atmosphere.mantleWaterMassKilograms = 1.0e20;
            const auto& marsGrid = *frozenMars.grid;
            for (std::uint32_t cellIndex = 0U; cellIndex < frozenMars.columnCount(); ++cellIndex) {
                const double coordinateX = marsGrid.cellDirections[cellIndex].coordinateX;
                setUniformThermalColumn(frozenMars, cellIndex, 210.0, 1650.0 + 120.0 * coordinateX, 85'000.0, 7'000.0,
                                        0.0, 0.0);
                frozenMars.mantleVelocityEastMetersPerSecond[cellIndex] =
                    (0.08 / chronology::secondsPerJulianYear) * coordinateX;
            }
            planetColumns::computeColumnIsostasy(frozenMars);
            std::vector<core::Vector3Double> zeroSlabForces(frozenMars.columnCount(), core::Vector3Double{});
            const auto wetSpeed = columnTectonics::solveThinViscousSheetPlateVelocity(
                *wetEarth, zeroSlabForces, 1.0e6 * chronology::secondsPerJulianYear, &workQueue);
            const auto frozenMarsSpeed = columnTectonics::solveThinViscousSheetPlateVelocity(
                frozenMars, zeroSlabForces, 1.0e6 * chronology::secondsPerJulianYear, &workQueue);
            if (currentTest.verbose) {
                std::printf("  [wetEarth vs frozenMars] wetMax=%.3e m/s marsMax=%.3e m/s ratio=%.2f\n",
                            wetSpeed.maximumPlateSpeedMetersPerSecond, frozenMarsSpeed.maximumPlateSpeedMetersPerSecond,
                            wetSpeed.maximumPlateSpeedMetersPerSecond /
                                std::max(frozenMarsSpeed.maximumPlateSpeedMetersPerSecond, 1.0e-30));
            }
            requireSimulationCondition(
                failures,
                planetColumns::computePlanetarySurfaceHydrationFraction(frozenMars, 210.0) == 0.0 &&
                    wetSpeed.maximumPlateSpeedMetersPerSecond > 1.5 * frozenMarsSpeed.maximumPlateSpeedMetersPerSecond,
                "Unified ColumnHydration.hpp enforces cryosphere dry-yield stiffening on frozen 210 K Mars in both "
                "flexure and tectonics");
        }
    }

    // 5f. Wilson-cycle breakup rheology & rifting invariants: plume (+100 K) + suture craton weakening (Buck 2004,
    //     2006), overriding subduction back-arc softening, decompression keel erosion, 300 Myr suture preservation,
    //     and unglued divergent continental rift Kaus GPE stabilization with exact 1T == 4T bitwise parity.
    auto breakupColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, breakupColumns.has_value(), "Wilson-cycle breakup L3 fixture initializes");
    if (breakupColumns) {
        const auto& breakupGrid = *breakupColumns->grid;
        const std::uint32_t breakupCellCount = breakupColumns->columnCount();
        const std::size_t breakupEdgeCount = breakupColumns->edgeCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < breakupCellCount; ++cellIndex) {
            setUniformThermalColumn(*breakupColumns, cellIndex, 270.0, 1600.0, 185'000.0, 7'000.0, 35'000.0, 140'000.0);
            breakupColumns->brittleDamage[cellIndex] = 0.0;
            breakupColumns->lithosphereFabric[cellIndex] = 0.0;
            breakupColumns->slabPullLoadKilogramsPerSquareMeter[cellIndex] = 0.0;
        }
        std::vector<std::uint8_t> claimedCells(breakupCellCount, 0U);
        std::array<std::size_t, 5U> disjointEdges{};
        std::size_t collectedEdgeCount = 0U;
        for (std::size_t edgeIndex = 0U; edgeIndex < breakupEdgeCount && collectedEdgeCount < disjointEdges.size();
             ++edgeIndex) {
            const auto& edge = breakupGrid.edges[edgeIndex];
            if (claimedCells[edge.firstCellIndex] == 0U && claimedCells[edge.secondCellIndex] == 0U) {
                claimedCells[edge.firstCellIndex] = 1U;
                claimedCells[edge.secondCellIndex] = 1U;
                disjointEdges[collectedEdgeCount++] = edgeIndex;
            }
        }
        requireSimulationCondition(failures, collectedEdgeCount == disjointEdges.size(),
                                   "Found 5 disjoint edges for Wilson-cycle rheology verification");
        if (collectedEdgeCount == disjointEdges.size()) {
            const std::size_t coldCratonEdgeIndex = disjointEdges[0U];
            const std::size_t hotPlumeEdgeIndex = disjointEdges[1U];
            const std::size_t hotSutureEdgeIndex = disjointEdges[2U];
            const std::size_t backArcEdgeIndex = disjointEdges[3U];
            const std::size_t passiveMarginEdgeIndex = disjointEdges[4U];

            const auto configureEdgeEndpoints = [&](std::size_t edgeIndex, double mantleTemperatureKelvin,
                                                    double brittleDamageValue) {
                const auto& edge = breakupGrid.edges[edgeIndex];
                for (const std::uint32_t cellIndex : {edge.firstCellIndex, edge.secondCellIndex}) {
                    setUniformThermalColumn(*breakupColumns, cellIndex, 270.0, mantleTemperatureKelvin, 185'000.0,
                                            7'000.0, 35'000.0, 140'000.0);
                    breakupColumns->brittleDamage[cellIndex] = brittleDamageValue;
                }
            };
            configureEdgeEndpoints(hotPlumeEdgeIndex, 1760.0, 0.0);
            configureEdgeEndpoints(hotSutureEdgeIndex, 1760.0, 0.50);

            const auto& backArcEdge = breakupGrid.edges[backArcEdgeIndex];
            setUniformThermalColumn(*breakupColumns, backArcEdge.firstCellIndex, 270.0, 1600.0, 95'000.0, 7'000.0, 0.0,
                                    0.0);
            breakupColumns->slabPullLoadKilogramsPerSquareMeter[backArcEdge.firstCellIndex] =
                columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*breakupColumns,
                                                                                      backArcEdge.firstCellIndex);
            const auto& passiveEdge = breakupGrid.edges[passiveMarginEdgeIndex];
            setUniformThermalColumn(*breakupColumns, passiveEdge.firstCellIndex, 270.0, 1600.0, 95'000.0, 7'000.0, 0.0,
                                    0.0);
            breakupColumns->slabPullLoadKilogramsPerSquareMeter[passiveEdge.firstCellIndex] = 0.0;
            planetColumns::computeColumnIsostasy(*breakupColumns);

            columnTectonics::PlateVelocityWorkspace rheologyWorkspace{};
            const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(breakupCellCount);
            const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(breakupEdgeCount);
            const std::size_t cellChunkCount =
                planetColumns::computeDeterministicChunkCount(breakupCellCount, cellChunkSize);
            const auto preparation = columnTectonics::detail::preparePlateDrivingForcesAndWarmStart(
                *breakupColumns, cellChunkSize, cellChunkCount, rheologyWorkspace, &workQueue);
            columnTectonics::detail::evaluateStaticPlateEdgeRheology(
                *breakupColumns, preparation.dryYieldStiffeningMultiplier, preparation.meanMantleTemperatureKelvin,
                edgeChunkSize, rheologyWorkspace, &workQueue);

            const auto& coldRheology = rheologyWorkspace.staticEdgeRheology[coldCratonEdgeIndex];
            const auto& hotPlumeRheology = rheologyWorkspace.staticEdgeRheology[hotPlumeEdgeIndex];
            const auto& hotSutureRheology = rheologyWorkspace.staticEdgeRheology[hotSutureEdgeIndex];
            const auto& backArcRheology = rheologyWorkspace.staticEdgeRheology[backArcEdgeIndex];
            const auto& passiveMarginRheology = rheologyWorkspace.staticEdgeRheology[passiveMarginEdgeIndex];

            const double rawCratonFactor = columnTectonics::computeCratonViscosityFactor(140'000.0, 35'000.0);
            const double expectedColdViscosity =
                columnTectonics::intactLithosphereViscosityPascalSeconds * rawCratonFactor;
            const double plumeExcessKelvin = std::max(0.0, 1760.0 - preparation.meanMantleTemperatureKelvin);
            const double thermalWeakening =
                math::evaluateSmoothStep(columnTectonics::plumeThermalWeakeningStartExcessKelvin,
                                         columnTectonics::plumeThermalWeakeningFullExcessKelvin, plumeExcessKelvin);
            const double thermalRetention =
                1.0 - columnTectonics::plumeCratonStiffeningWeakeningFraction * thermalWeakening;
            const double expectedPlumeViscosity = columnTectonics::intactLithosphereViscosityPascalSeconds *
                                                  (1.0 + thermalRetention * (rawCratonFactor - 1.0));
            const double rawMarginCratonFactor = columnTectonics::computeCratonViscosityFactor(70'000.0, 17'500.0);
            const double expectedBackArcViscosity =
                columnTectonics::intactLithosphereViscosityPascalSeconds *
                (1.0 + (1.0 - columnTectonics::backArcCratonStiffeningWeakeningFraction *
                                  backArcRheology.subductionTrenchContrast) *
                           (rawMarginCratonFactor - 1.0));

            requireSimulationNear(failures, "Cold craton retains full rigid viscosity stiffening",
                                  coldRheology.damagedViscosityPascalSeconds, expectedColdViscosity,
                                  expectedColdViscosity * 1.0e-12, "Pa*s");
            requireSimulationNear(failures, "Hot +100 K plume weakens craton viscosity cleanly",
                                  hotPlumeRheology.damagedViscosityPascalSeconds, expectedPlumeViscosity,
                                  expectedPlumeViscosity * 1.0e-12, "Pa*s");
            requireSimulationCondition(
                failures,
                hotPlumeRheology.yieldStressPascals < 0.72 * coldRheology.yieldStressPascals &&
                    hotSutureRheology.yieldStressPascals < 0.60 * hotPlumeRheology.yieldStressPascals &&
                    hotSutureRheology.damagedViscosityPascalSeconds <
                        0.40 * hotPlumeRheology.damagedViscosityPascalSeconds,
                "Hot sub-continental plume (+160 K) and suture weaken craton yield and viscosity cleanly (Buck 2004, "
                "2006) while cold craton stays rigid");
            requireSimulationCondition(
                failures,
                backArcRheology.subductionTrenchContrast > 0.70 &&
                    backArcRheology.damagedViscosityPascalSeconds <
                        0.85 * passiveMarginRheology.damagedViscosityPascalSeconds,
                "Active subduction back-arc softens overriding craton margin viscosity relative to passive margin");
            requireSimulationNear(failures, "Subduction back-arc craton viscosity matches analytical softening factor",
                                  backArcRheology.damagedViscosityPascalSeconds, expectedBackArcViscosity,
                                  expectedBackArcViscosity * 1.0e-12, "Pa*s");
        }

        // Decompression melt cratonic keel erosion (exp(-dB / 15 km)) with exact silicate mass & energy conservation.
        auto keelErosionColumns = planetEvolution::initializePlanetColumns(parameters);
        if (keelErosionColumns) {
            for (std::uint32_t cellIndex = 0U; cellIndex < keelErosionColumns->columnCount(); ++cellIndex) {
                setUniformThermalColumn(*keelErosionColumns, cellIndex, 270.0, 1600.0, 80'000.0, 7'000.0, 0.0, 0.0);
            }
            setUniformThermalColumn(*keelErosionColumns, 0U, 270.0, 1800.0, 25'000.0, 2'000.0, 10'000.0, 5'000.0);
            planetColumns::computeColumnIsostasy(*keelErosionColumns);
            const auto beforeKeelBalance = planetColumns::computePlanetColumnBalance(*keelErosionColumns);
            const double initialBasaltMeters = keelErosionColumns->basaltThicknessMeters[0U];
            const double initialKeelMeters = keelErosionColumns->cratonicKeelThicknessMeters[0U];
            columnTectonics::CrustalDifferentiationWorkspace keelWorkspace{};
            columnTectonics::ColumnTectonicsStepSummary keelSummary{};
            columnTectonics::differentiateCrustalColumnsSubstep(*keelErosionColumns, 0.0, 0.0, keelWorkspace,
                                                                keelSummary, &workQueue, nullptr, 0.0, 0.5);
            const auto afterKeelBalance = planetColumns::computePlanetColumnBalance(*keelErosionColumns);
            const double addedDecompressionBasaltMeters =
                keelErosionColumns->basaltThicknessMeters[0U] - initialBasaltMeters;
            const double expectedKeelMeters =
                initialKeelMeters * std::exp(-addedDecompressionBasaltMeters /
                                             columnTectonics::decompressionMeltKeelRejuvenationScaleMeters);
            const double keelMassDrift =
                std::abs(afterKeelBalance.totalMassKilograms - beforeKeelBalance.totalMassKilograms) /
                std::max(beforeKeelBalance.totalMassKilograms, 1.0);
            const double keelEnergyDrift =
                std::abs(afterKeelBalance.totalInternalEnergyJoules - beforeKeelBalance.totalInternalEnergyJoules) /
                std::max(std::abs(beforeKeelBalance.totalInternalEnergyJoules), 1.0);
            requireSimulationCondition(failures,
                                       addedDecompressionBasaltMeters > 500.0 && keelMassDrift < 1.0e-13 &&
                                           keelEnergyDrift < 1.0e-13,
                                       "Plume decompression melting emplaces basalt while conserving mass and energy");
            requireSimulationNear(failures, "Decompression melting erodes cratonic keel via exp(-dB / 15 km)",
                                  keelErosionColumns->cratonicKeelThicknessMeters[0U], expectedKeelMeters,
                                  expectedKeelMeters * 1.0e-12, "m");
        }

        // 300 Myr cratonic suture preservation: inactive cold cratonic scar retains > 50% damage over 100 Myr.
        auto sutureColumns = planetEvolution::initializePlanetColumns(parameters);
        if (sutureColumns) {
            for (std::uint32_t cellIndex = 0U; cellIndex < sutureColumns->columnCount(); ++cellIndex) {
                setUniformThermalColumn(*sutureColumns, cellIndex, 220.0, 1380.0, 85'000.0, 7'000.0, 35'000.0,
                                        140'000.0);
                sutureColumns->brittleDamage[cellIndex] = 0.0;
            }
            sutureColumns->brittleDamage[0U] = 0.80;
            std::vector<double> zeroStrainRate(sutureColumns->edgeCount(), 0.0);
            columnTectonics::updateAdvectedPlateDamage(*sutureColumns, zeroStrainRate,
                                                       100.0e6 * chronology::secondsPerJulianYear, &workQueue);
            requireSimulationCondition(
                failures, sutureColumns->brittleDamage[0U] > 0.50 && sutureColumns->brittleDamage[0U] < 0.80,
                "300 Myr cratonic suture healing preserves inactive collisional scars over "
                "100 Myr Wilson-cycle residence");
        }

        // Ruptured divergent continental rift (D = 0.99) is NOT glued by Kaus GPE stabilization (direct law check +
        // end-to-end 2 Myr vs 0 Myr plate velocity solve with exact 1T == 4T bitwise parity).
        {
            const double twoMillionYearsSeconds = columnTectonics::maximumKausStabilizationDurationSeconds;
            const columnTectonics::StaticPlateEdgeRheology sampleContinentalEdge{
                .meanSolid = 1.0,
                .maximumStabilizationViscosityMeters = 1.0e30,
                .maximumThickenedCrustWeight = 35'000.0 / (35'000.0 + 2'000.0),
                .deltaThickenedCrustWeight = 0.0,
                .meanGravitationalPotentialEnergyStiffness = 6.0e12,
                .deltaGravitationalPotentialEnergyStiffness = 0.0,
            };
            const columnTectonics::PicardPlateEdgeState divergentRiftState{
                .normalStrainWeight = 1.0,
                .convergentTrenchFactor = 0.0,
                .convergentThickeningWeight = 0.0,
            };
            const columnTectonics::PicardPlateEdgeState convergentThrustState{
                .normalStrainWeight = 1.0,
                .convergentTrenchFactor = 0.0,
                .convergentThickeningWeight = 1.0,
            };
            const double divergentStabilization =
                columnTectonics::detail::computeEdgeGravitationalPotentialEnergyStabilizationViscosityMeters(
                    sampleContinentalEdge, divergentRiftState, 0.99, twoMillionYearsSeconds);
            const double convergentStabilization =
                columnTectonics::detail::computeEdgeGravitationalPotentialEnergyStabilizationViscosityMeters(
                    sampleContinentalEdge, convergentThrustState, 0.99, twoMillionYearsSeconds);
            const double expectedDivergentStabilization =
                twoMillionYearsSeconds * (0.01 * 0.01) *
                sampleContinentalEdge.meanGravitationalPotentialEnergyStiffness;
            const double expectedConvergentStabilization =
                twoMillionYearsSeconds * sampleContinentalEdge.maximumThickenedCrustWeight *
                (columnTectonics::convergentThickenedFaultStabilizationFloor +
                 (1.0 - columnTectonics::convergentThickenedFaultStabilizationFloor) * (0.01 * 0.01)) *
                sampleContinentalEdge.meanGravitationalPotentialEnergyStiffness;
            requireSimulationNear(failures, "Divergent D=0.99 rift Kaus GPE stabilization drops to intactFraction^2",
                                  divergentStabilization, expectedDivergentStabilization,
                                  expectedDivergentStabilization * 1.0e-12, "Pa*s*m");
            requireSimulationNear(failures, "Convergent D=0.99 thrust Kaus GPE stabilization retains attenuated floor",
                                  convergentStabilization, expectedConvergentStabilization,
                                  expectedConvergentStabilization * 1.0e-12, "Pa*s*m");
            requireSimulationCondition(failures, divergentStabilization < 1.0e-3 * convergentStabilization,
                                       "Divergent ruptured continental rift drops >1,000x below convergent Kaus floor");

            auto riftSolveColumns = planetEvolution::initializePlanetColumns(parameters);
            if (riftSolveColumns) {
                const auto& riftGrid = *riftSolveColumns->grid;
                const std::uint32_t riftCellCount = riftSolveColumns->columnCount();
                const std::size_t riftEdgeCount = riftSolveColumns->edgeCount();
                for (std::uint32_t cellIndex = 0U; cellIndex < riftCellCount; ++cellIndex) {
                    const double hemisphereSign = (riftGrid.cellDirections[cellIndex].coordinateY >= 0.0) ? 1.0 : -1.0;
                    setUniformThermalColumn(*riftSolveColumns, cellIndex, 270.0, 1640.0, 85'000.0, 7'000.0, 35'000.0,
                                            140'000.0);
                    riftSolveColumns->brittleDamage[cellIndex] = 0.0;
                    riftSolveColumns->mantleVelocityEastMetersPerSecond[cellIndex] = 0.0;
                    riftSolveColumns->mantleVelocityNorthMetersPerSecond[cellIndex] =
                        hemisphereSign * (0.06 / chronology::secondsPerJulianYear);
                }
                for (std::size_t edgeIndex = 0U; edgeIndex < riftEdgeCount; ++edgeIndex) {
                    const auto& edge = riftGrid.edges[edgeIndex];
                    if ((riftGrid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                        (riftGrid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0)) {
                        riftSolveColumns->brittleDamage[edge.firstCellIndex] = 0.99;
                        riftSolveColumns->brittleDamage[edge.secondCellIndex] = 0.99;
                    }
                }
                planetColumns::computeColumnIsostasy(*riftSolveColumns);
                std::vector<core::Vector3Double> zeroSlabForces(riftCellCount, core::Vector3Double{});
                const auto zeroDurationVelocity = columnTectonics::solveThinViscousSheetPlateVelocity(
                    *riftSolveColumns, zeroSlabForces, 0.0, nullptr);
                const auto stabilizedSingleThread = columnTectonics::solveThinViscousSheetPlateVelocity(
                    *riftSolveColumns, zeroSlabForces, twoMillionYearsSeconds, nullptr);
                const auto stabilizedFourThreads = columnTectonics::solveThinViscousSheetPlateVelocity(
                    *riftSolveColumns, zeroSlabForces, twoMillionYearsSeconds, &workQueue);

                const auto measureEquatorialOpeningSpeed = [&](const columnTectonics::PlateVelocitySolveOutput& solve) {
                    double openingSum = 0.0;
                    std::size_t count = 0U;
                    for (std::size_t edgeIndex = 0U; edgeIndex < riftEdgeCount; ++edgeIndex) {
                        const auto& edge = riftGrid.edges[edgeIndex];
                        if ((riftGrid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                            (riftGrid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0)) {
                            const double convergence =
                                core::computeDotProduct(solve.plateVelocity3dMetersPerSecond[edge.firstCellIndex],
                                                        edge.outwardTangentFromFirst) +
                                core::computeDotProduct(solve.plateVelocity3dMetersPerSecond[edge.secondCellIndex],
                                                        edge.outwardTangentFromSecond);
                            openingSum += std::max(0.0, -convergence);
                            ++count;
                        }
                    }
                    return openingSum / static_cast<double>(std::max<std::size_t>(count, 1U));
                };
                const double zeroDurationOpening = measureEquatorialOpeningSpeed(zeroDurationVelocity);
                const double stabilizedOpening = measureEquatorialOpeningSpeed(stabilizedSingleThread);
                const bool riftParityExact =
                    std::memcmp(stabilizedSingleThread.plateVelocity3dMetersPerSecond.data(),
                                stabilizedFourThreads.plateVelocity3dMetersPerSecond.data(),
                                static_cast<std::size_t>(riftCellCount) * sizeof(core::Vector3Double)) == 0;
                requireSimulationCondition(
                    failures,
                    zeroDurationOpening > 0.0 && stabilizedOpening > 0.90 * zeroDurationOpening && riftParityExact,
                    "Ruptured D=0.99 divergent continental rift opens freely at dt=2 Myr without Kaus glue and "
                    "preserves 1T == 4T bitwise parity");
            }
        }
    }
}

void runRigidPlateMultigridAuditChecks(int& failures, core::WorkQueue& workQueue) {
    // 6. Multi-level 3-DOF rigid-body AMG + FPCG(1) convergence, solution accuracy, in-place refresh, and exact
    //    1T == 4T bitwise parity on an L5 high-contrast (1000x) fractured spherical multi-plate membrane.
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(5U, 6'371'000.0);
    const std::uint32_t cellCount = grid->totalCellCount;
    const std::size_t edgeCount = grid->edges.size();

    std::vector<double> cellBasalStiffness(cellCount, 1.0e15);
    std::vector<double> edgeStiffness(edgeCount, 1.0e18);
    std::vector<double> edgeDamage(edgeCount, 0.0);
    std::vector<core::Vector3Double> rightHandSide(cellCount);

    // Carve a global multi-plate fault network (~25% weakened edges with 1000x stiffness drop) across S^2.
    std::size_t weakenedEdgeCount = 0U;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid->edges[edgeIndex];
        const auto& firstDirection = grid->cellDirections[edge.firstCellIndex];
        const auto& secondDirection = grid->cellDirections[edge.secondCellIndex];
        const double midpointX = 0.5 * (firstDirection.coordinateX + secondDirection.coordinateX);
        const double midpointY = 0.5 * (firstDirection.coordinateY + secondDirection.coordinateY);
        const double midpointZ = 0.5 * (firstDirection.coordinateZ + secondDirection.coordinateZ);
        const bool crossesFaultBand = (std::abs(midpointZ) < 0.14) ||
                                      (std::abs(midpointX) < 0.12 && midpointY > -0.2) ||
                                      (std::abs(midpointY - 0.5 * midpointX) < 0.10);
        if (crossesFaultBand) {
            edgeStiffness[edgeIndex] = 1.0e15;
            edgeDamage[edgeIndex] = 0.85;
            ++weakenedEdgeCount;
        }
    }
    requireSimulationCondition(failures, weakenedEdgeCount * 10U >= edgeCount,
                               "Rigid-plate AMG L5 fixture creates >= 10% fractured fault network");

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const auto& east = grid->cellEastTangents[cellIndex];
        const auto& north = grid->cellNorthTangents[cellIndex];
        const double drivingEast = 1.0e14 * (direction.coordinateX - 0.5 * direction.coordinateZ);
        const double drivingNorth = 1.0e14 * (direction.coordinateY + 0.4 * direction.coordinateX);
        rightHandSide[cellIndex] =
            core::addVectors(core::scaleVector(east, drivingEast), core::scaleVector(north, drivingNorth));
    }

    // 6a. Smooth intact L5 membrane stays on cached geometric V-cycle (does not activate rigid-plate AMG).
    columnFracture::MembraneSolverWorkspace intactWorkspace{};
    intactWorkspace.ensureGeometry(*grid);
    intactWorkspace.rightHandSideNewtons = rightHandSide;
    intactWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    std::vector<double> uniformStiffness(edgeCount, 1.0e18);
    std::vector<double> zeroDamage(edgeCount, 0.0);
    const auto intactReport =
        columnFracture::solveMatrixFreeMembraneEquilibrium(*grid, cellBasalStiffness, uniformStiffness, intactWorkspace,
                                                           200U, 2.0e-4, &workQueue, zeroDamage, true, true, true);
    requireSimulationCondition(failures,
                               !intactWorkspace.useRigidPlateMultigrid && intactReport.relativeResidual <= 2.0e-4,
                               "Intact L5 membrane stays on geometric V-cycle and converges <= 2e-4");

    // 6b. Fractured 1000x L5 membrane activates 3-DOF rigid-plate AMG + FPCG(1), converges rapidly, and matches
    //     independent unpreconditioned/Jacobi reference to < 2e-3 relative L2.
    columnFracture::MembraneSolverWorkspace rigidWorkspaceParallel{};
    rigidWorkspaceParallel.ensureGeometry(*grid);
    rigidWorkspaceParallel.rightHandSideNewtons = rightHandSide;
    rigidWorkspaceParallel.displacementMeters.assign(cellCount, core::Vector3Double{});
    const auto rigidReportParallel = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *grid, cellBasalStiffness, edgeStiffness, rigidWorkspaceParallel, 120U, 2.0e-4, &workQueue, edgeDamage, true,
        true, true);
    requireSimulationCondition(failures, rigidWorkspaceParallel.useRigidPlateMultigrid,
                               "Fractured 1000x L5 membrane activates 3-DOF rigid-plate algebraic multigrid");
    requireSimulationCondition(
        failures, rigidReportParallel.relativeResidual <= 2.0e-4 && rigidReportParallel.iterations <= 60U,
        "3-DOF rigid-plate AMG + FPCG(1) converges <= 2e-4 within 60 iterations on 1000x L5 faults");

    columnFracture::MembraneSolverWorkspace rigidWorkspaceSerial{};
    rigidWorkspaceSerial.ensureGeometry(*grid);
    rigidWorkspaceSerial.rightHandSideNewtons = rightHandSide;
    rigidWorkspaceSerial.displacementMeters.assign(cellCount, core::Vector3Double{});
    const auto rigidReportSerial = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *grid, cellBasalStiffness, edgeStiffness, rigidWorkspaceSerial, 120U, 2.0e-4, nullptr, edgeDamage, true, true,
        true);
    const bool buildParityExact =
        (rigidReportParallel.iterations == rigidReportSerial.iterations) &&
        (std::memcmp(rigidWorkspaceParallel.displacementMeters.data(), rigidWorkspaceSerial.displacementMeters.data(),
                     static_cast<std::size_t>(cellCount) * sizeof(core::Vector3Double)) == 0);
    requireSimulationCondition(
        failures, buildParityExact,
        "3-DOF rigid-plate AMG + FPCG(1) full build + solve maintains exact 1T == 4T bitwise parity");

    columnFracture::MembraneSolverWorkspace referenceWorkspace{};
    referenceWorkspace.ensureGeometry(*grid);
    referenceWorkspace.rightHandSideNewtons = rightHandSide;
    referenceWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    const auto referenceReport =
        columnFracture::solveMatrixFreeMembraneEquilibrium(*grid, cellBasalStiffness, edgeStiffness, referenceWorkspace,
                                                           1500U, 1.0e-5, &workQueue, edgeDamage, false, true, true);
    requireSimulationCondition(failures, referenceReport.relativeResidual <= 1.0e-5,
                               "Independent block-Jacobi reference converges <= 1e-5 on 1000x L5 faults");

    double differenceNormSquared = 0.0;
    double referenceNormSquared = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto difference = core::subtractVectors(rigidWorkspaceParallel.displacementMeters[cellIndex],
                                                      referenceWorkspace.displacementMeters[cellIndex]);
        differenceNormSquared += core::computeDotProduct(difference, difference);
        referenceNormSquared += core::computeDotProduct(referenceWorkspace.displacementMeters[cellIndex],
                                                        referenceWorkspace.displacementMeters[cellIndex]);
    }
    const double relativeSolutionError = std::sqrt(differenceNormSquared / std::max(referenceNormSquared, 1.0e-30));
    requireSimulationCondition(failures, relativeSolutionError <= 2.0e-3,
                               "3-DOF rigid-plate AMG solution matches independent block-Jacobi reference within 2e-3");

    // 6c. In-place value refresh (rebuildPreconditioner=true, rebuildPreconditionerTopology=false) after 2x stiffness
    //     perturbation converges cleanly and preserves exact 1T == 4T bitwise parity.
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; edgeIndex += 5U) {
        edgeStiffness[edgeIndex] *= 2.0;
    }
    rigidWorkspaceParallel.rightHandSideNewtons = rightHandSide;
    rigidWorkspaceSerial.rightHandSideNewtons = std::move(rightHandSide);
    const auto refreshReportParallel = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *grid, cellBasalStiffness, edgeStiffness, rigidWorkspaceParallel, 120U, 2.0e-4, &workQueue, edgeDamage, true,
        true, false);
    const auto refreshReportSerial = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *grid, cellBasalStiffness, edgeStiffness, rigidWorkspaceSerial, 120U, 2.0e-4, nullptr, edgeDamage, true, true,
        false);
    const bool refreshParityExact =
        (refreshReportParallel.iterations == refreshReportSerial.iterations) &&
        (std::memcmp(rigidWorkspaceParallel.displacementMeters.data(), rigidWorkspaceSerial.displacementMeters.data(),
                     static_cast<std::size_t>(cellCount) * sizeof(core::Vector3Double)) == 0);
    requireSimulationCondition(
        failures,
        refreshReportParallel.relativeResidual <= 2.0e-4 && refreshReportParallel.iterations <= 60U &&
            refreshParityExact,
        "3-DOF rigid-plate AMG in-place value refresh converges <= 2e-4 with exact 1T == 4T parity");

    // 6d. Cross-run / mode-toggle / zero-RHS cache isolation: a shared workspace transitioning fractured A -> intact
    //     (rebuildTopology=true) -> fractured B (rebuildTopology=false) AND fractured A -> zero-RHS
    //     (rebuildTopology=true) -> fractured B (rebuildPreconditioner=false, rebuildTopology=false) must match a cold
    //     workspace solving fractured B bit-for-bit.
    std::vector<double> secondFaultStiffness(edgeCount, 1.0e18);
    std::vector<double> secondFaultDamage(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid->edges[edgeIndex];
        const auto& firstDirection = grid->cellDirections[edge.firstCellIndex];
        const auto& secondDirection = grid->cellDirections[edge.secondCellIndex];
        const double midpointX = 0.5 * (firstDirection.coordinateX + secondDirection.coordinateX);
        const double midpointY = 0.5 * (firstDirection.coordinateY + secondDirection.coordinateY);
        if (std::abs(midpointY) < 0.14 || std::abs(midpointX - 0.4 * midpointY) < 0.12) {
            secondFaultStiffness[edgeIndex] = 1.0e15;
            secondFaultDamage[edgeIndex] = 0.85;
        }
    }
    std::vector<core::Vector3Double> freshRightHandSide(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const auto& east = grid->cellEastTangents[cellIndex];
        const auto& north = grid->cellNorthTangents[cellIndex];
        freshRightHandSide[cellIndex] =
            core::addVectors(core::scaleVector(east, 1.0e14 * (direction.coordinateY - 0.3 * direction.coordinateX)),
                             core::scaleVector(north, 1.0e14 * (direction.coordinateZ + 0.5 * direction.coordinateY)));
    }
    columnFracture::MembraneSolverWorkspace coldWorkspaceSecond{};
    coldWorkspaceSecond.ensureGeometry(*grid);
    coldWorkspaceSecond.rightHandSideNewtons = freshRightHandSide;
    coldWorkspaceSecond.displacementMeters.assign(cellCount, core::Vector3Double{});
    const auto coldReportSecond = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *grid, cellBasalStiffness, secondFaultStiffness, coldWorkspaceSecond, 120U, 2.0e-4, &workQueue,
        secondFaultDamage, true, true, true);

    columnFracture::MembraneSolverWorkspace reusedWorkspace{};
    reusedWorkspace.ensureGeometry(*grid);
    reusedWorkspace.rightHandSideNewtons = freshRightHandSide;
    reusedWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    (void)columnFracture::solveMatrixFreeMembraneEquilibrium(*grid, cellBasalStiffness, edgeStiffness, reusedWorkspace,
                                                             120U, 2.0e-4, &workQueue, edgeDamage, true, true, true);
    reusedWorkspace.rightHandSideNewtons = freshRightHandSide;
    reusedWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    (void)columnFracture::solveMatrixFreeMembraneEquilibrium(*grid, cellBasalStiffness, uniformStiffness,
                                                             reusedWorkspace, 120U, 2.0e-4, &workQueue, zeroDamage,
                                                             true, true, true);
    reusedWorkspace.rightHandSideNewtons = freshRightHandSide;
    reusedWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    const auto modeToggleReportSecond = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *grid, cellBasalStiffness, secondFaultStiffness, reusedWorkspace, 120U, 2.0e-4, &workQueue, secondFaultDamage,
        true, true, false);
    const bool modeToggleExact =
        (modeToggleReportSecond.iterations == coldReportSecond.iterations) &&
        (std::memcmp(reusedWorkspace.displacementMeters.data(), coldWorkspaceSecond.displacementMeters.data(),
                     static_cast<std::size_t>(cellCount) * sizeof(core::Vector3Double)) == 0);
    requireSimulationCondition(
        failures, modeToggleExact,
        "Rigid-plate AMG resets stale hierarchy on mode toggle to match cold replay bit-for-bit");

    reusedWorkspace.rightHandSideNewtons = freshRightHandSide;
    reusedWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    (void)columnFracture::solveMatrixFreeMembraneEquilibrium(*grid, cellBasalStiffness, edgeStiffness, reusedWorkspace,
                                                             120U, 2.0e-4, &workQueue, edgeDamage, true, true, true);
    reusedWorkspace.rightHandSideNewtons.assign(cellCount, core::Vector3Double{});
    reusedWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    (void)columnFracture::solveMatrixFreeMembraneEquilibrium(*grid, cellBasalStiffness, edgeStiffness, reusedWorkspace,
                                                             120U, 2.0e-4, &workQueue, edgeDamage, true, true, true);
    requireSimulationCondition(failures, !reusedWorkspace.rigidPlateMultigridHierarchy.isValid,
                               "Zero-RHS solve with rebuildTopology=true invalidates cached rigid-plate AMG hierarchy");
    reusedWorkspace.rightHandSideNewtons = freshRightHandSide;
    reusedWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    const auto postZeroRightHandSideReport = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *grid, cellBasalStiffness, secondFaultStiffness, reusedWorkspace, 120U, 2.0e-4, &workQueue, secondFaultDamage,
        true, false, false);
    const bool postZeroRightHandSideExact =
        (postZeroRightHandSideReport.iterations == coldReportSecond.iterations) &&
        (std::memcmp(reusedWorkspace.displacementMeters.data(), coldWorkspaceSecond.displacementMeters.data(),
                     static_cast<std::size_t>(cellCount) * sizeof(core::Vector3Double)) == 0);
    requireSimulationCondition(failures, postZeroRightHandSideExact,
                               "Rigid-plate AMG resets stale hierarchy on zero-RHS rebuild to match cold replay");

    // 6e. Sparsity-slot growth (0 -> >0 stiffness on an inter-aggregate boundary edge during in-place refresh)
    //     triggers automatic full rebuild fallback and matches a cold solve bit-for-bit.
    std::vector<double> zeroedBandStiffness = secondFaultStiffness;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        if (secondFaultDamage[edgeIndex] >= 0.35) {
            zeroedBandStiffness[edgeIndex] = 0.0;
        }
    }
    columnFracture::MembraneSolverWorkspace sparsityWorkspace{};
    sparsityWorkspace.ensureGeometry(*grid);
    sparsityWorkspace.rightHandSideNewtons = freshRightHandSide;
    sparsityWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    (void)columnFracture::solveMatrixFreeMembraneEquilibrium(*grid, cellBasalStiffness, zeroedBandStiffness,
                                                             sparsityWorkspace, 120U, 2.0e-4, &workQueue,
                                                             secondFaultDamage, true, true, true);
    sparsityWorkspace.rightHandSideNewtons = std::move(freshRightHandSide);
    sparsityWorkspace.displacementMeters.assign(cellCount, core::Vector3Double{});
    const auto recoveredReportSecond = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *grid, cellBasalStiffness, secondFaultStiffness, sparsityWorkspace, 120U, 2.0e-4, &workQueue, secondFaultDamage,
        true, true, false);
    const bool recoveredExact =
        (recoveredReportSecond.iterations == coldReportSecond.iterations) &&
        (std::memcmp(sparsityWorkspace.displacementMeters.data(), coldWorkspaceSecond.displacementMeters.data(),
                     static_cast<std::size_t>(cellCount) * sizeof(core::Vector3Double)) == 0);
    requireSimulationCondition(
        failures, recoveredReportSecond.relativeResidual <= 2.0e-4 && recoveredExact,
        "In-place refresh detects 0 -> >0 stiffness sparsity growth and rebuilds exact Galerkin");

    // 6f. Configurable minimumRigidPlateMultigridSubdivisionLevel: L4 fractured membrane keeps geometric MG at default
    //     threshold 5U, activates 3-DOF rigid-plate AMG at threshold 4U, and matches reference with exact 1T == 4T
    //     parity.
    const auto gridLevelFour = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, 6'371'000.0);
    const std::uint32_t levelFourCells = gridLevelFour->totalCellCount;
    const std::size_t levelFourEdges = gridLevelFour->edges.size();
    std::vector<double> levelFourBasal(levelFourCells, 1.0e15);
    std::vector<double> levelFourStiffness(levelFourEdges, 1.0e18);
    std::vector<double> levelFourDamage(levelFourEdges, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < levelFourEdges; ++edgeIndex) {
        const auto& edge = gridLevelFour->edges[edgeIndex];
        const auto& firstDirection = gridLevelFour->cellDirections[edge.firstCellIndex];
        const auto& secondDirection = gridLevelFour->cellDirections[edge.secondCellIndex];
        const double midpointZ = 0.5 * (firstDirection.coordinateZ + secondDirection.coordinateZ);
        const double midpointX = 0.5 * (firstDirection.coordinateX + secondDirection.coordinateX);
        if (std::abs(midpointZ) < 0.14 || std::abs(midpointX) < 0.12) {
            levelFourStiffness[edgeIndex] = 1.0e15;
            levelFourDamage[edgeIndex] = 0.85;
        }
    }
    std::vector<core::Vector3Double> levelFourRightHandSide(levelFourCells);
    for (std::uint32_t cellIndex = 0U; cellIndex < levelFourCells; ++cellIndex) {
        const auto& direction = gridLevelFour->cellDirections[cellIndex];
        levelFourRightHandSide[cellIndex] = core::addVectors(
            core::scaleVector(gridLevelFour->cellEastTangents[cellIndex], 1.0e14 * direction.coordinateX),
            core::scaleVector(gridLevelFour->cellNorthTangents[cellIndex], 1.0e14 * direction.coordinateY));
    }
    columnFracture::MembraneSolverWorkspace levelFourDefaultWorkspace{};
    levelFourDefaultWorkspace.ensureGeometry(*gridLevelFour);
    levelFourDefaultWorkspace.rightHandSideNewtons = levelFourRightHandSide;
    levelFourDefaultWorkspace.displacementMeters.assign(levelFourCells, core::Vector3Double{});
    const auto levelFourDefaultReport = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *gridLevelFour, levelFourBasal, levelFourStiffness, levelFourDefaultWorkspace, 120U, 2.0e-4, &workQueue,
        levelFourDamage, true, true, true);
    columnFracture::MembraneSolverWorkspace levelFourRigidParallel{};
    levelFourRigidParallel.ensureGeometry(*gridLevelFour);
    levelFourRigidParallel.rightHandSideNewtons = levelFourRightHandSide;
    levelFourRigidParallel.displacementMeters.assign(levelFourCells, core::Vector3Double{});
    const auto levelFourRigidParallelReport = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *gridLevelFour, levelFourBasal, levelFourStiffness, levelFourRigidParallel, 120U, 2.0e-4, &workQueue,
        levelFourDamage, true, true, true, 4U);
    columnFracture::MembraneSolverWorkspace levelFourRigidSerial{};
    levelFourRigidSerial.ensureGeometry(*gridLevelFour);
    levelFourRigidSerial.rightHandSideNewtons = levelFourRightHandSide;
    levelFourRigidSerial.displacementMeters.assign(levelFourCells, core::Vector3Double{});
    const auto levelFourRigidSerialReport = columnFracture::solveMatrixFreeMembraneEquilibrium(
        *gridLevelFour, levelFourBasal, levelFourStiffness, levelFourRigidSerial, 120U, 2.0e-4, nullptr,
        levelFourDamage, true, true, true, 4U);
    const bool levelFourRigidParity =
        (levelFourRigidParallelReport.iterations == levelFourRigidSerialReport.iterations) &&
        (std::memcmp(levelFourRigidParallel.displacementMeters.data(), levelFourRigidSerial.displacementMeters.data(),
                     static_cast<std::size_t>(levelFourCells) * sizeof(core::Vector3Double)) == 0);
    requireSimulationCondition(
        failures,
        !levelFourDefaultWorkspace.useRigidPlateMultigrid && levelFourRigidParallel.useRigidPlateMultigrid &&
            levelFourDefaultReport.relativeResidual <= 2.0e-4 &&
            levelFourRigidParallelReport.relativeResidual <= 2.0e-4 && levelFourRigidParity,
        "solveMatrixFreeMembraneEquilibrium supports configurable L4 rigid-plate AMG threshold with exact 1T == 4T "
        "parity while preserving default L5+ threshold");

    // 6g. Fractured L4 plate-reorganization Picard convergence accuracy: warm-started plate velocity oriented
    // orthogonal
    //     to new mantle + slab-pull forcing across a fractured multi-plate network must converge tightly against a
    //     multi-pass fixed-point Picard reference without premature Eisenstat-Walker exit.
    planetColumns::PlanetParameters reorganizationParameters{};
    reorganizationParameters.subdivisionLevel = 4U;
    reorganizationParameters.seed = 42ULL;
    reorganizationParameters.enableAtmosphere = true;
    auto reorganizationColumns = planetEvolution::initializePlanetColumns(reorganizationParameters);
    requireSimulationCondition(failures, reorganizationColumns.has_value(),
                               "Fractured L4 Picard reorganization fixture builds");
    if (reorganizationColumns) {
        reorganizationColumns->atmosphere.condensedSurfaceWaterMassKilograms = 1.4e21;
        const auto& reorganizationGrid = *reorganizationColumns->grid;
        const std::uint32_t reorganizationCellCount = reorganizationColumns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < reorganizationCellCount; ++cellIndex) {
            const auto& direction = reorganizationGrid.cellDirections[cellIndex];
            const bool continent = direction.coordinateX > 0.45 && direction.coordinateY > -0.20;
            setUniformThermalColumn(*reorganizationColumns, cellIndex, 288.0, 1650.0 + 110.0 * direction.coordinateZ,
                                    continent ? 110'000.0 : 80'000.0, 7'000.0, continent ? 34'000.0 : 0.0,
                                    continent ? 60'000.0 : 0.0);
            const bool onFault = (std::abs(direction.coordinateZ) < 0.14) ||
                                 (std::abs(direction.coordinateX - 0.35 * direction.coordinateY) < 0.12);
            reorganizationColumns->brittleDamage[cellIndex] = onFault ? 0.90 : 0.02;
            // Warm-start velocity points Eastward while new mantle forcing rotates Northward + oblique.
            reorganizationColumns->plateVelocityEastMetersPerSecond[cellIndex] =
                (0.03 / chronology::secondsPerJulianYear) * (0.6 + 0.4 * direction.coordinateY);
            reorganizationColumns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
            reorganizationColumns->mantleVelocityEastMetersPerSecond[cellIndex] =
                (-0.02 / chronology::secondsPerJulianYear) * direction.coordinateZ;
            reorganizationColumns->mantleVelocityNorthMetersPerSecond[cellIndex] =
                (0.045 / chronology::secondsPerJulianYear) * (0.7 + 0.3 * direction.coordinateX);
        }
        planetColumns::computeColumnIsostasy(*reorganizationColumns);
        std::vector<core::Vector3Double> reorganizationSlabForces(reorganizationCellCount, core::Vector3Double{});
        for (std::uint32_t cellIndex = 0U; cellIndex < reorganizationCellCount; ++cellIndex) {
            const auto& direction = reorganizationGrid.cellDirections[cellIndex];
            if (direction.coordinateZ >= 0.0 && direction.coordinateZ < 0.08 && direction.coordinateX < 0.20) {
                const double area = reorganizationGrid.cellAreasSquareMeters[cellIndex];
                const double trenchLength = std::sqrt(std::max(area, 1.0));
                reorganizationSlabForces[cellIndex] =
                    core::scaleVector(reorganizationGrid.cellNorthTangents[cellIndex], 0.8e12 * trenchLength);
            }
        }
        const double stepDurationSeconds = 1.0e6 * chronology::secondsPerJulianYear;
        const auto singleSolve = columnTectonics::solveThinViscousSheetPlateVelocity(
            *reorganizationColumns, reorganizationSlabForces, stepDurationSeconds, &workQueue, false);

        // Compute an independent tight-Picard ground-truth reference (40 full passes at strict 2e-4 linear tolerance,
        // zero Eisenstat-Walker relaxation and zero early exit) on the exact same fractured L4 plate system.
        columnTectonics::PlateVelocityWorkspace referenceWorkspace{};
        const std::size_t reorganizationEdgeCount = reorganizationGrid.edges.size();
        const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(reorganizationCellCount);
        const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(reorganizationEdgeCount);
        const std::size_t cellChunkCount =
            planetColumns::computeDeterministicChunkCount(reorganizationCellCount, cellChunkSize);
        const std::size_t edgeChunkCount =
            planetColumns::computeDeterministicChunkCount(reorganizationEdgeCount, edgeChunkSize);
        const auto strainRateGeometry = columnTectonics::acquireStaticStrainRateGeometry(reorganizationGrid);
        const auto drivingPreparation = columnTectonics::detail::preparePlateDrivingForcesAndWarmStart(
            *reorganizationColumns, cellChunkSize, cellChunkCount, referenceWorkspace, &workQueue);
        columnTectonics::detail::evaluateStaticPlateEdgeRheology(
            *reorganizationColumns, drivingPreparation.dryYieldStiffeningMultiplier,
            drivingPreparation.meanMantleTemperatureKelvin, edgeChunkSize, referenceWorkspace, &workQueue);
        static_cast<void>(columnTectonics::detail::initializePlateVelocitySystem(
            reorganizationGrid, *strainRateGeometry, drivingPreparation.hasCommittedPlateVelocity, false,
            stepDurationSeconds, edgeChunkSize, cellChunkCount, edgeChunkCount, referenceWorkspace, &workQueue));
        static_cast<void>(columnTectonics::detail::assembleRightHandSideWithSlabPull(
            reorganizationGrid, reorganizationSlabForces, {}, false, 1.0, cellChunkSize, cellChunkCount,
            referenceWorkspace, &workQueue));
        double referenceMaximumLogViscosityChange = 0.0;
        double twentyPassMaximumLogViscosityChange = 0.0;
        std::vector<core::Vector3Double> twentyPassVelocity;
        constexpr std::uint32_t tightReferencePasses = 40U;
        for (std::uint32_t pass = 0U; pass < tightReferencePasses; ++pass) {
            const bool finalPass = (pass + 1U == tightReferencePasses);
            static_cast<void>(columnFracture::solveMatrixFreeMembraneEquilibrium(
                reorganizationGrid, referenceWorkspace.cellTotalDragStiffness, referenceWorkspace.edgeViscousStiffness,
                referenceWorkspace.membraneWorkspace, 400U, columnTectonics::plateVelocitySolverRelativeTolerance,
                nullptr, referenceWorkspace.edgeEffectiveYieldFraction, true, true, pass == 0U, 4U));
            static_cast<void>(columnTectonics::detail::clampProjectAndMeasurePicardVelocityChange(
                reorganizationGrid, cellChunkSize, cellChunkCount, !finalPass, referenceWorkspace, nullptr));
            const auto update = columnTectonics::detail::evaluateAndUpdatePlatePicardRheology(
                reorganizationGrid, *strainRateGeometry, pass, finalPass, !finalPass && pass >= 2U, false,
                stepDurationSeconds, edgeChunkSize, edgeChunkCount, referenceWorkspace, &workQueue);
            referenceMaximumLogViscosityChange = update.globalMaximumLogChange;
            if (pass + 1U == columnTectonics::viscoPlasticPicardIterationCount) {
                twentyPassMaximumLogViscosityChange = update.globalMaximumLogChange;
                twentyPassVelocity = referenceWorkspace.membraneWorkspace.displacementMeters;
            }
        }
        double differenceNormSquared = 0.0;
        double twentyPassDifferenceSquared = 0.0;
        double referenceNormSquared = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < reorganizationCellCount; ++cellIndex) {
            const auto& referenceVelocity = referenceWorkspace.membraneWorkspace.displacementMeters[cellIndex];
            const auto velocityDifference =
                core::subtractVectors(singleSolve.plateVelocity3dMetersPerSecond[cellIndex], referenceVelocity);
            const auto twentyPassDifference = core::subtractVectors(
                singleSolve.plateVelocity3dMetersPerSecond[cellIndex], twentyPassVelocity[cellIndex]);
            differenceNormSquared += core::computeDotProduct(velocityDifference, velocityDifference);
            twentyPassDifferenceSquared += core::computeDotProduct(twentyPassDifference, twentyPassDifference);
            referenceNormSquared += core::computeDotProduct(referenceVelocity, referenceVelocity);
        }
        const double relativeVelocityEuclideanError =
            std::sqrt(differenceNormSquared / std::max(referenceNormSquared, 1.0e-30));
        const double relativeVelocityErrorVersusTwentyPass =
            std::sqrt(twentyPassDifferenceSquared / std::max(referenceNormSquared, 1.0e-30));
        if (currentTest.verbose) {
            std::printf("  [columnGeodynamics-picard-reorganization] iterations=%u linearResidual=%.3e "
                        "maximumLogViscosity=%.3e referenceTwentyLogViscosity=%.3e referenceFortyLogViscosity=%.3e "
                        "relativeVelocityTwenty=%.3e relativeVelocityForty=%.3e\n",
                        singleSolve.solverIterations, singleSolve.finalLinearRelativeResidual,
                        singleSolve.finalMaximumLogViscosityChange, twentyPassMaximumLogViscosityChange,
                        referenceMaximumLogViscosityChange, relativeVelocityErrorVersusTwentyPass,
                        relativeVelocityEuclideanError);
        }
        requireSimulationCondition(
            failures,
            singleSolve.finalLinearRelativeResidual <= 2.0e-4 && singleSolve.finalMaximumLogViscosityChange < 0.45 &&
                relativeVelocityErrorVersusTwentyPass < 0.025 && relativeVelocityEuclideanError < 0.03,
            "Fractured L4 plate reorganization converges tightly against fixed-point Picard reference without "
            "premature Eisenstat-Walker exit");

        // Verify Picard early exit has zero deadlock when warm-started with an initial linear residual in the
        // (2e-3, 5e-3] band where intermediate FPCG exits with 0 iterations, converges tightly against the converged
        // solution, and preserves exact 1T == 4T bitwise parity.
        auto warmPerturbedColumns = *reorganizationColumns;
        for (std::uint32_t cellIndex = 0U; cellIndex < reorganizationCellCount; ++cellIndex) {
            const auto& convergedVelocity = singleSolve.plateVelocity3dMetersPerSecond[cellIndex];
            const double perturbedScale = 1.0 + 0.003 * ((cellIndex % 2U == 0U) ? 1.0 : -1.0);
            warmPerturbedColumns.plateVelocityEastMetersPerSecond[cellIndex] =
                perturbedScale *
                core::computeDotProduct(convergedVelocity, reorganizationGrid.cellEastTangents[cellIndex]);
            warmPerturbedColumns.plateVelocityNorthMetersPerSecond[cellIndex] =
                perturbedScale *
                core::computeDotProduct(convergedVelocity, reorganizationGrid.cellNorthTangents[cellIndex]);
        }
        const auto warmSolveSingleThread = columnTectonics::solveThinViscousSheetPlateVelocity(
            warmPerturbedColumns, reorganizationSlabForces, stepDurationSeconds, nullptr, false);
        const auto warmSolveMultiThread = columnTectonics::solveThinViscousSheetPlateVelocity(
            warmPerturbedColumns, reorganizationSlabForces, stepDurationSeconds, &workQueue, false);
        double warmDifferenceSquared = 0.0;
        double singleSolveNormSquared = 0.0;
        const auto doublesBitwiseEqual = [](double first, double second) noexcept -> bool {
            return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
        };
        bool warmBitwiseParity =
            warmSolveSingleThread.solverIterations == warmSolveMultiThread.solverIterations &&
            doublesBitwiseEqual(warmSolveSingleThread.finalLinearRelativeResidual,
                                warmSolveMultiThread.finalLinearRelativeResidual) &&
            warmSolveSingleThread.plateVelocity3dMetersPerSecond.size() ==
                warmSolveMultiThread.plateVelocity3dMetersPerSecond.size() &&
            warmSolveSingleThread.edgeYieldFraction.size() == warmSolveMultiThread.edgeYieldFraction.size();
        if (warmBitwiseParity) {
            for (std::size_t edgeIndex = 0U; edgeIndex < warmSolveSingleThread.edgeYieldFraction.size(); ++edgeIndex) {
                warmBitwiseParity &= doublesBitwiseEqual(warmSolveSingleThread.edgeYieldFraction[edgeIndex],
                                                         warmSolveMultiThread.edgeYieldFraction[edgeIndex]);
            }
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < reorganizationCellCount; ++cellIndex) {
            const auto& leftVelocity = warmSolveSingleThread.plateVelocity3dMetersPerSecond[cellIndex];
            const auto& rightVelocity = warmSolveMultiThread.plateVelocity3dMetersPerSecond[cellIndex];
            warmBitwiseParity &= doublesBitwiseEqual(leftVelocity.coordinateX, rightVelocity.coordinateX) &&
                                 doublesBitwiseEqual(leftVelocity.coordinateY, rightVelocity.coordinateY) &&
                                 doublesBitwiseEqual(leftVelocity.coordinateZ, rightVelocity.coordinateZ);
            const auto velocityDifference =
                core::subtractVectors(leftVelocity, singleSolve.plateVelocity3dMetersPerSecond[cellIndex]);
            warmDifferenceSquared += core::computeDotProduct(velocityDifference, velocityDifference);
            singleSolveNormSquared += core::computeDotProduct(singleSolve.plateVelocity3dMetersPerSecond[cellIndex],
                                                              singleSolve.plateVelocity3dMetersPerSecond[cellIndex]);
        }
        const double warmRelativeVelocityError =
            std::sqrt(warmDifferenceSquared / std::max(singleSolveNormSquared, 1.0e-30));
        requireSimulationCondition(
            failures,
            warmSolveSingleThread.solverIterations < singleSolve.solverIterations &&
                warmSolveSingleThread.finalLinearRelativeResidual <= 2.0e-4 && warmRelativeVelocityError < 1.0e-2 &&
                warmBitwiseParity,
            "Warm-started Picard plate solver exits early without residual-band deadlock, matches converged velocity "
            "to < 1%, and preserves exact 1T == 4T bitwise parity");
    }
}

void runColumnDeformationFieldAuditChecks(int& failures) {
    // 7. Read-only tectonic deformation field snapshot: Killing invariance, analytical strain regimes, healed ridge
    //    control, slab-pull scarp polarity, empty-grid safety, zero PlanetColumns mutation, and bitwise determinism.
    const auto emptySnapshot = columnTectonics::evaluateColumnDeformationField(planetColumns::PlanetColumns{});
    requireSimulationCondition(failures, emptySnapshot.columnCount() == 0U,
                               "evaluateColumnDeformationField handles uninitialized empty PlanetColumns cleanly");

    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 4U;
    parameters.seed = 42ULL;
    parameters.enableAtmosphere = false;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Deformation field audit L4 fixture initializes");
    if (!columns) {
        return;
    }

    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    const std::size_t edgeCount = columns->edgeCount();
    const double planetRadiusMeters = grid.planetRadiusMeters;

    const auto resetFlatBasaltState = [&](planetColumns::PlanetColumns& targetColumns) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            setUniformThermalColumn(targetColumns, cellIndex, 285.0, 1650.0, 80'000.0, 7'000.0, 0.0, 0.0);
            targetColumns.elevationMeters[cellIndex] = 0.0;
            targetColumns.plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
            targetColumns.plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
            targetColumns.lithosphereFabric[cellIndex] = 0.0;
            targetColumns.slabPullForceNewtonsPerMeter[cellIndex] = 0.0;
            targetColumns.slabPullDirectionEast[cellIndex] = 0.0;
            targetColumns.slabPullDirectionNorth[cellIndex] = 0.0;
            targetColumns.brittleDamage[cellIndex] = 0.0;
        }
    };

    // 7a. Pure oblique rigid-body rotation on S^2 with damaged edges -> exact Killing invariance (0 convergence, 0
    // shear).
    resetFlatBasaltState(*columns);
    const core::Vector3Double rigidAngularVelocity{0.3e-14, -0.5e-14, 0.8e-14};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& normal = grid.cellDirections[cellIndex];
        const core::Vector3Double surfacePosition = core::scaleVector(normal, planetRadiusMeters);
        const core::Vector3Double rigidVelocity = core::computeCrossProduct(rigidAngularVelocity, surfacePosition);
        columns->plateVelocityEastMetersPerSecond[cellIndex] =
            core::computeDotProduct(rigidVelocity, grid.cellEastTangents[cellIndex]);
        columns->plateVelocityNorthMetersPerSecond[cellIndex] =
            core::computeDotProduct(rigidVelocity, grid.cellNorthTangents[cellIndex]);
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->brittleDamage[cellIndex] = ((cellIndex % 2U) == 0U) ? 0.75 : 0.25;
    }
    const auto rigidSnapshot = columnTectonics::evaluateColumnDeformationField(*columns);
    double maximumRigidConvergence = 0.0;
    double maximumRigidDeviatoricShear = 0.0;
    double maximumStrikeUnitError = 0.0;
    double maximumDamageMismatch = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumRigidConvergence =
            std::max(maximumRigidConvergence,
                     std::abs(static_cast<double>(rigidSnapshot.signedConvergencePerSecond[cellIndex])));
        maximumRigidDeviatoricShear =
            std::max(maximumRigidDeviatoricShear,
                     std::abs(static_cast<double>(rigidSnapshot.deviatoricShearRatePerSecond[cellIndex])));
        const double strikeLength = std::hypot(static_cast<double>(rigidSnapshot.principalStrikeEast[cellIndex]),
                                               static_cast<double>(rigidSnapshot.principalStrikeNorth[cellIndex]));
        maximumStrikeUnitError = std::max(maximumStrikeUnitError, std::abs(strikeLength - 1.0));
        double expectedDamage = 0.0;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            expectedDamage = std::max(expectedDamage, planetColumns::evaluateColumnEdgeDamage(
                                                          *columns, grid.cellIncidentEdgeIndices[cellIndex][slot]));
        }
        maximumDamageMismatch = std::max(
            maximumDamageMismatch,
            std::abs(static_cast<double>(rigidSnapshot.maximumIncidentEdgeDamage[cellIndex]) - expectedDamage));
    }
    requireSimulationNear(failures, "Pure rigid-body rotation has zero Killing-invariant convergence",
                          maximumRigidConvergence, 0.0, 1.0e-25, "1/s");
    requireSimulationNear(failures, "Pure rigid-body rotation has zero Killing-invariant deviatoric shear",
                          maximumRigidDeviatoricShear, 0.0, 1.0e-25, "1/s");
    requireSimulationCondition(failures, maximumStrikeUnitError < 1.0e-5 && maximumDamageMismatch < 1.0e-6,
                               "Deformation snapshot maintains unit strike vectors and exact incident edge damage");

    // 7b. Analytical convergent shortening, divergent extension, East-West shortening, and pure strike-slip shear.
    constexpr double prescribedStrainRatePerSecond = 5.0e-15;

    // Meridional convergence toward equator: vN = -k * R * sin(lat) -> c = +k, gammaDev = 0.5 * k, strike = East-West.
    resetFlatBasaltState(*columns);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->plateVelocityNorthMetersPerSecond[cellIndex] =
            -prescribedStrainRatePerSecond * planetRadiusMeters * grid.cellDirections[cellIndex].coordinateY;
    }
    const auto convergentSnapshot = columnTectonics::evaluateColumnDeformationField(*columns);

    // Meridional divergence away from equator: vN = +k * R * sin(lat) -> c = -k, gammaDev = 0.5 * k, strike =
    // East-West.
    resetFlatBasaltState(*columns);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->plateVelocityNorthMetersPerSecond[cellIndex] =
            prescribedStrainRatePerSecond * planetRadiusMeters * grid.cellDirections[cellIndex].coordinateY;
    }
    const auto divergentSnapshot = columnTectonics::evaluateColumnDeformationField(*columns);

    // Pure strike-slip simple shear at equator: vE = +k * R * sin(lat), vN = 0 -> c = 0, gammaDev = 0.5 * k,
    // shortening axis = (-1, 1)/sqrt(2), strike perpendicular to shortening = (+1, +1)/sqrt(2).
    resetFlatBasaltState(*columns);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->plateVelocityEastMetersPerSecond[cellIndex] =
            prescribedStrainRatePerSecond * planetRadiusMeters * grid.cellDirections[cellIndex].coordinateY;
    }
    const auto strikeSlipSnapshot = columnTectonics::evaluateColumnDeformationField(*columns);

    double convergentErrorMaximum = 0.0;
    double convergentShearErrorMaximum = 0.0;
    double convergentStrikeMinimumEast = 1.0;
    double divergentErrorMaximum = 0.0;
    double divergentShearErrorMaximum = 0.0;
    double divergentStrikeMinimumEast = 1.0;
    double strikeSlipConvergenceMaximum = 0.0;
    double strikeSlipShearErrorMaximum = 0.0;
    double strikeSlipDiagonalDotMinimum = 1.0;
    std::uint32_t equatorialSampleCount = 0U;
    const double inverseSquareRootTwo = 1.0 / std::sqrt(2.0);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (std::abs(grid.cellDirections[cellIndex].coordinateY) > 0.04) {
            continue;
        }
        ++equatorialSampleCount;
        convergentErrorMaximum =
            std::max(convergentErrorMaximum,
                     std::abs(static_cast<double>(convergentSnapshot.signedConvergencePerSecond[cellIndex]) -
                              prescribedStrainRatePerSecond));
        convergentShearErrorMaximum =
            std::max(convergentShearErrorMaximum,
                     std::abs(static_cast<double>(convergentSnapshot.deviatoricShearRatePerSecond[cellIndex]) -
                              0.5 * prescribedStrainRatePerSecond));
        convergentStrikeMinimumEast = std::min(convergentStrikeMinimumEast,
                                               static_cast<double>(convergentSnapshot.principalStrikeEast[cellIndex]));

        divergentErrorMaximum =
            std::max(divergentErrorMaximum,
                     std::abs(static_cast<double>(divergentSnapshot.signedConvergencePerSecond[cellIndex]) +
                              prescribedStrainRatePerSecond));
        divergentShearErrorMaximum =
            std::max(divergentShearErrorMaximum,
                     std::abs(static_cast<double>(divergentSnapshot.deviatoricShearRatePerSecond[cellIndex]) -
                              0.5 * prescribedStrainRatePerSecond));
        divergentStrikeMinimumEast =
            std::min(divergentStrikeMinimumEast, static_cast<double>(divergentSnapshot.principalStrikeEast[cellIndex]));

        strikeSlipConvergenceMaximum =
            std::max(strikeSlipConvergenceMaximum,
                     std::abs(static_cast<double>(strikeSlipSnapshot.signedConvergencePerSecond[cellIndex])));
        strikeSlipShearErrorMaximum =
            std::max(strikeSlipShearErrorMaximum,
                     std::abs(static_cast<double>(strikeSlipSnapshot.deviatoricShearRatePerSecond[cellIndex]) -
                              0.5 * prescribedStrainRatePerSecond));
        const double diagonalDot = (static_cast<double>(strikeSlipSnapshot.principalStrikeEast[cellIndex]) +
                                    static_cast<double>(strikeSlipSnapshot.principalStrikeNorth[cellIndex])) *
                                   inverseSquareRootTwo;
        strikeSlipDiagonalDotMinimum = std::min(strikeSlipDiagonalDotMinimum, diagonalDot);
    }
    requireSimulationCondition(failures, equatorialSampleCount >= 20U,
                               "Equatorial deformation control samples >= 20 Voronoi cells");
    requireSimulationNear(failures, "Meridional shortening matches analytical positive convergence +k",
                          convergentErrorMaximum, 0.0, 0.03 * prescribedStrainRatePerSecond, "1/s");
    requireSimulationNear(failures, "Meridional shortening matches analytical deviatoric shear 0.5*k",
                          convergentShearErrorMaximum, 0.0, 0.03 * prescribedStrainRatePerSecond, "1/s");
    requireSimulationCondition(failures, convergentStrikeMinimumEast > 0.995,
                               "Meridional shortening aligns canonical strike coherently East-West (perpendicular)");
    requireSimulationNear(failures, "Meridional extension matches analytical negative convergence -k",
                          divergentErrorMaximum, 0.0, 0.03 * prescribedStrainRatePerSecond, "1/s");
    requireSimulationNear(failures, "Meridional extension matches analytical deviatoric shear 0.5*k",
                          divergentShearErrorMaximum, 0.0, 0.03 * prescribedStrainRatePerSecond, "1/s");
    requireSimulationCondition(failures, divergentStrikeMinimumEast > 0.995,
                               "Meridional extension aligns canonical strike coherently East-West (perpendicular)");
    requireSimulationNear(failures, "Pure strike-slip simple shear has zero horizontal convergence",
                          strikeSlipConvergenceMaximum, 0.0, 0.02 * prescribedStrainRatePerSecond, "1/s");
    requireSimulationNear(failures, "Pure strike-slip simple shear matches analytical deviatoric shear 0.5*k",
                          strikeSlipShearErrorMaximum, 0.0, 0.03 * prescribedStrainRatePerSecond, "1/s");
    requireSimulationCondition(
        failures, strikeSlipDiagonalDotMinimum > 0.995,
        "Pure strike-slip simple shear aligns canonical strike perpendicular to compressive axis (+45 deg)");

    // East-West shortening near (1, 0, 0) verifies North-South strike coherence without cardinal branch-cut jitter.
    resetFlatBasaltState(*columns);
    const core::Vector3Double referenceEastAxis{0.0, 0.0, -1.0};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& normal = grid.cellDirections[cellIndex];
        const double projection = core::computeDotProduct(normal, referenceEastAxis);
        const core::Vector3Double tangentEastAxis =
            core::subtractVectors(referenceEastAxis, core::scaleVector(normal, projection));
        const core::Vector3Double velocity =
            core::scaleVector(tangentEastAxis, -prescribedStrainRatePerSecond * planetRadiusMeters * projection);
        columns->plateVelocityEastMetersPerSecond[cellIndex] =
            core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
        columns->plateVelocityNorthMetersPerSecond[cellIndex] =
            core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
    }
    const auto eastWestShorteningSnapshot = columnTectonics::evaluateColumnDeformationField(*columns);
    double minimumNorthStrikeComponent = 1.0;
    std::uint32_t eastWestSampleCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& normal = grid.cellDirections[cellIndex];
        if (normal.coordinateX > 0.97 && std::abs(normal.coordinateY) < 0.12 && std::abs(normal.coordinateZ) < 0.12) {
            ++eastWestSampleCount;
            minimumNorthStrikeComponent =
                std::min(minimumNorthStrikeComponent,
                         static_cast<double>(eastWestShorteningSnapshot.principalStrikeNorth[cellIndex]));
        }
    }
    requireSimulationCondition(
        failures, eastWestSampleCount >= 5U && minimumNorthStrikeComponent > 0.985,
        "East-West shortening aligns canonical strike smoothly North-South without 180-deg branch-cut jitter");

    // 7c. Localized discontinuous transform fault (two rigid hemispheres rotating oppositely across a damaged equator):
    //     plate interiors stay strictly strain-free while equatorial fault cells report rigid-spin-free transform
    //     shear.
    resetFlatBasaltState(*columns);
    const core::Vector3Double northHemisphereSpin{0.0, 4.0e-15, 0.0};
    const core::Vector3Double southHemisphereSpin{0.0, -4.0e-15, 0.0};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& normal = grid.cellDirections[cellIndex];
        const auto& hemisphereSpin = (normal.coordinateY >= 0.0) ? northHemisphereSpin : southHemisphereSpin;
        const core::Vector3Double surfacePosition = core::scaleVector(normal, planetRadiusMeters);
        const core::Vector3Double velocity = core::computeCrossProduct(hemisphereSpin, surfacePosition);
        columns->plateVelocityEastMetersPerSecond[cellIndex] =
            core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
        columns->plateVelocityNorthMetersPerSecond[cellIndex] =
            core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        if ((grid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
            (grid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0)) {
            columns->brittleDamage[edge.firstCellIndex] = 0.90;
            columns->brittleDamage[edge.secondCellIndex] = 0.90;
        }
    }
    const auto transformFaultSnapshot = columnTectonics::evaluateColumnDeformationField(*columns);
    double maximumInteriorTransformShear = 0.0;
    double minimumFaultTransformShear = 1.0;
    std::uint32_t transformFaultCellCount = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double shearValue = static_cast<double>(transformFaultSnapshot.deviatoricShearRatePerSecond[cellIndex]);
        if (std::abs(grid.cellDirections[cellIndex].coordinateY) > 0.30) {
            maximumInteriorTransformShear = std::max(maximumInteriorTransformShear, shearValue);
        } else if (transformFaultSnapshot.maximumIncidentEdgeDamage[cellIndex] > 0.85F) {
            ++transformFaultCellCount;
            minimumFaultTransformShear = std::min(minimumFaultTransformShear, shearValue);
        }
    }
    requireSimulationNear(failures, "Rigid plate interiors away from transform fault have zero deviatoric shear",
                          maximumInteriorTransformShear, 0.0, 1.0e-25, "1/s");
    requireSimulationCondition(failures, transformFaultCellCount >= 20U && minimumFaultTransformShear > 1.0e-14,
                               "Damaged equatorial transform fault captures localized rigid-spin-free edge shear");

    // 7d. Exact linear orthographic elevation ramp h(r) = s0 * R * y -> exact analytical gradient (0, s0) at equator.
    resetFlatBasaltState(*columns);
    constexpr double prescribedLinearSlope = 4.0e-3;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->elevationMeters[cellIndex] =
            prescribedLinearSlope * planetRadiusMeters * grid.cellDirections[cellIndex].coordinateY;
    }
    const auto linearSlopeSnapshot = columnTectonics::evaluateColumnDeformationField(*columns);
    double maximumLinearSlopeError = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (std::abs(grid.cellDirections[cellIndex].coordinateY) > 0.04) {
            continue;
        }
        const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - grid.cellDirections[cellIndex].coordinateY *
                                                                        grid.cellDirections[cellIndex].coordinateY));
        const double expectedSlopeNorth = prescribedLinearSlope * cosineLatitude;
        maximumLinearSlopeError =
            std::max(maximumLinearSlopeError,
                     std::hypot(static_cast<double>(linearSlopeSnapshot.topographicGradientEast[cellIndex]),
                                static_cast<double>(linearSlopeSnapshot.topographicGradientNorth[cellIndex]) -
                                    expectedSlopeNorth));
    }
    requireSimulationNear(failures, "Orthographic topographic gradient reproduces exact linear equatorial ramp",
                          maximumLinearSlopeError, 0.0, 1.0e-3 * prescribedLinearSlope, "m/m");

    // 7e. Healed static zero-velocity felsic ridge control + slab-pull asymmetric scarp polarity + non-mutation/replay.
    resetFlatBasaltState(*columns);
    constexpr double ridgePeakElevationMeters = 4'000.0;
    constexpr double ridgePeakFelsicMeters = 30'000.0;
    constexpr double ridgeHalfWidthMeters = 1'200'000.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double latitudeRadians = std::asin(std::clamp(grid.cellDirections[cellIndex].coordinateY, -1.0, 1.0));
        const double northDistanceMeters = planetRadiusMeters * latitudeRadians;
        const double gaussianProfile = std::exp(-0.5 * (northDistanceMeters * northDistanceMeters) /
                                                (ridgeHalfWidthMeters * ridgeHalfWidthMeters));
        const double felsicThicknessMeters = ridgePeakFelsicMeters * gaussianProfile;
        setUniformThermalColumn(*columns, cellIndex, 285.0, 1650.0, 80'000.0, 7'000.0, felsicThicknessMeters, 0.0);
        columns->elevationMeters[cellIndex] = ridgePeakElevationMeters * gaussianProfile;
        if (grid.cellDirections[cellIndex].coordinateX > 0.90 && latitudeRadians < -0.06 && latitudeRadians > -0.22) {
            columns->slabPullForceNewtonsPerMeter[cellIndex] = 2.0e12;
            columns->slabPullDirectionEast[cellIndex] = 0.0;
            columns->slabPullDirectionNorth[cellIndex] = 1.0;
        }
    }
    const auto columnsBeforeEvaluation = *columns;
    const auto ridgeSnapshotFirst = columnTectonics::evaluateColumnDeformationField(*columns);
    const auto ridgeSnapshotSecond = columnTectonics::evaluateColumnDeformationField(*columns);

    double maximumGradientError = 0.0;
    double maximumAnalyticalSlope = 0.0;
    double minimumCrestAndFlankEastAxialAlignment = 1.0;
    double maximumStaticStrainRate = 0.0;
    double maximumThicknessError = 0.0;
    double maximumFelsicFractionError = 0.0;
    double maximumCrestPolarityMagnitude = 0.0;
    double minimumSlabMarginPolarity = 1.0;
    std::uint32_t crestSampleCount = 0U;
    std::uint32_t flankSampleCount = 0U;
    std::uint32_t slabMarginSampleCount = 0U;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumStaticStrainRate = std::max(
            maximumStaticStrainRate,
            std::max(std::abs(static_cast<double>(ridgeSnapshotFirst.signedConvergencePerSecond[cellIndex])),
                     std::abs(static_cast<double>(ridgeSnapshotFirst.deviatoricShearRatePerSecond[cellIndex]))));
        const double expectedThickness =
            columns->basaltThicknessMeters[cellIndex] + columns->felsicThicknessMeters[cellIndex];
        maximumThicknessError = std::max(
            maximumThicknessError,
            std::abs(static_cast<double>(ridgeSnapshotFirst.crustalThicknessMeters[cellIndex]) - expectedThickness));
        const double silicateMass = columns->basaltMassKilograms[cellIndex] + columns->felsicMassKilograms[cellIndex];
        const double expectedFelsicFraction =
            silicateMass > 0.0 ? (columns->felsicMassKilograms[cellIndex] / silicateMass) : 0.0;
        maximumFelsicFractionError =
            std::max(maximumFelsicFractionError,
                     std::abs(static_cast<double>(ridgeSnapshotFirst.felsicSilicateFraction[cellIndex]) -
                              expectedFelsicFraction));

        const double latitudeRadians = std::asin(std::clamp(grid.cellDirections[cellIndex].coordinateY, -1.0, 1.0));
        const double northDistanceMeters = planetRadiusMeters * latitudeRadians;
        if (std::abs(northDistanceMeters) < 1.2 * ridgeHalfWidthMeters) {
            const double gaussianProfile = std::exp(-0.5 * (northDistanceMeters * northDistanceMeters) /
                                                    (ridgeHalfWidthMeters * ridgeHalfWidthMeters));
            const double analyticalSlopeNorth = -ridgePeakElevationMeters * gaussianProfile *
                                                (northDistanceMeters / (ridgeHalfWidthMeters * ridgeHalfWidthMeters));
            const double measuredSlopeEast = static_cast<double>(ridgeSnapshotFirst.topographicGradientEast[cellIndex]);
            const double measuredSlopeNorth =
                static_cast<double>(ridgeSnapshotFirst.topographicGradientNorth[cellIndex]);
            maximumAnalyticalSlope = std::max(maximumAnalyticalSlope, std::abs(analyticalSlopeNorth));
            maximumGradientError = std::max(maximumGradientError,
                                            std::hypot(measuredSlopeEast, measuredSlopeNorth - analyticalSlopeNorth));

            const double eastAxialAlignment =
                std::abs(static_cast<double>(ridgeSnapshotFirst.principalStrikeEast[cellIndex]));
            minimumCrestAndFlankEastAxialAlignment =
                std::min(minimumCrestAndFlankEastAxialAlignment, eastAxialAlignment);
            if (std::abs(northDistanceMeters) < 120'000.0) {
                ++crestSampleCount;
                maximumCrestPolarityMagnitude =
                    std::max(maximumCrestPolarityMagnitude,
                             std::abs(static_cast<double>(ridgeSnapshotFirst.scarpPolarityCrossStrike[cellIndex])));
            } else {
                ++flankSampleCount;
            }
            if (columns->slabPullForceNewtonsPerMeter[cellIndex] > 0.0) {
                ++slabMarginSampleCount;
                minimumSlabMarginPolarity =
                    std::min(minimumSlabMarginPolarity,
                             static_cast<double>(ridgeSnapshotFirst.scarpPolarityCrossStrike[cellIndex]));
            }
        }
    }

    if (currentTest.verbose) {
        std::printf("  [deformation ridge] relGradErr=%.4f, minEastAlign=%.4f, maxCrestPol=%.3f, minSlabPol=%.3f\n",
                    maximumGradientError / std::max(maximumAnalyticalSlope, 1.0e-30),
                    minimumCrestAndFlankEastAxialAlignment, maximumCrestPolarityMagnitude, minimumSlabMarginPolarity);
    }

    const bool columnsUntouched =
        (columns->elevationMeters == columnsBeforeEvaluation.elevationMeters) &&
        (columns->plateVelocityEastMetersPerSecond == columnsBeforeEvaluation.plateVelocityEastMetersPerSecond) &&
        (columns->plateVelocityNorthMetersPerSecond == columnsBeforeEvaluation.plateVelocityNorthMetersPerSecond) &&
        (columns->basaltThicknessMeters == columnsBeforeEvaluation.basaltThicknessMeters) &&
        (columns->felsicThicknessMeters == columnsBeforeEvaluation.felsicThicknessMeters) &&
        (columns->brittleDamage == columnsBeforeEvaluation.brittleDamage) &&
        (columns->slabPullForceNewtonsPerMeter == columnsBeforeEvaluation.slabPullForceNewtonsPerMeter);

    const auto buffersBitwiseEqual = [](const std::vector<float>& first, const std::vector<float>& second) noexcept {
        return first.size() == second.size() &&
               std::memcmp(first.data(), second.data(), first.size() * sizeof(float)) == 0;
    };
    const bool snapshotBitwiseIdentical =
        buffersBitwiseEqual(ridgeSnapshotFirst.signedConvergencePerSecond,
                            ridgeSnapshotSecond.signedConvergencePerSecond) &&
        buffersBitwiseEqual(ridgeSnapshotFirst.deviatoricShearRatePerSecond,
                            ridgeSnapshotSecond.deviatoricShearRatePerSecond) &&
        buffersBitwiseEqual(ridgeSnapshotFirst.principalStrikeEast, ridgeSnapshotSecond.principalStrikeEast) &&
        buffersBitwiseEqual(ridgeSnapshotFirst.principalStrikeNorth, ridgeSnapshotSecond.principalStrikeNorth) &&
        buffersBitwiseEqual(ridgeSnapshotFirst.topographicGradientEast, ridgeSnapshotSecond.topographicGradientEast) &&
        buffersBitwiseEqual(ridgeSnapshotFirst.topographicGradientNorth,
                            ridgeSnapshotSecond.topographicGradientNorth) &&
        buffersBitwiseEqual(ridgeSnapshotFirst.scarpPolarityCrossStrike,
                            ridgeSnapshotSecond.scarpPolarityCrossStrike) &&
        buffersBitwiseEqual(ridgeSnapshotFirst.maximumIncidentEdgeDamage,
                            ridgeSnapshotSecond.maximumIncidentEdgeDamage) &&
        buffersBitwiseEqual(ridgeSnapshotFirst.crustalThicknessMeters, ridgeSnapshotSecond.crustalThicknessMeters) &&
        buffersBitwiseEqual(ridgeSnapshotFirst.felsicSilicateFraction, ridgeSnapshotSecond.felsicSilicateFraction);

    requireSimulationCondition(failures, maximumStaticStrainRate == 0.0,
                               "Healed static zero-velocity ridge reports exact zero strain invariants");
    // L4 Voronoi spacing d ~ 480 km on sigma = 1200 km gives O((d/sigma)^2 / 3) ~ 5-6% 2nd-order truncation error.
    requireSimulationCondition(failures, maximumGradientError < 0.08 * maximumAnalyticalSlope,
                               "Healed static ridge orthographic topographic gradient matches analytical slope");
    requireSimulationCondition(
        failures, crestSampleCount >= 10U && flankSampleCount >= 40U && minimumCrestAndFlankEastAxialAlignment > 0.985,
        "Healed static ridge aligns principal strike parallel to ridge crest across both flanks and crest");
    requireSimulationCondition(
        failures,
        slabMarginSampleCount >= 3U && minimumSlabMarginPolarity > 0.90 && maximumCrestPolarityMagnitude < 0.50,
        "Slab-pull margin drives strong positive cross-strike scarp polarity while crest stays gentler");
    requireSimulationCondition(failures, maximumThicknessError < 1.0e-2 && maximumFelsicFractionError < 1.0e-6,
                               "Deformation snapshot reports exact crustalThicknessMeters and felsicSilicateFraction");
    requireSimulationCondition(
        failures, columnsUntouched && snapshotBitwiseIdentical,
        "evaluateColumnDeformationField preserves PlanetColumns immutably and repeats bit-for-bit");

    // 7f. Flat zero-velocity uniform-crust lithosphereFabric fallback aligns strike perpendicular to fabric gradient.
    resetFlatBasaltState(*columns);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        columns->lithosphereFabric[cellIndex] = grid.cellDirections[cellIndex].coordinateY;
    }
    const auto fabricFallbackSnapshot = columnTectonics::evaluateColumnDeformationField(*columns);
    double minimumFabricEastAlignment = 1.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (std::abs(grid.cellDirections[cellIndex].coordinateY) > 0.08) {
            continue;
        }
        minimumFabricEastAlignment =
            std::min(minimumFabricEastAlignment,
                     std::abs(static_cast<double>(fabricFallbackSnapshot.principalStrikeEast[cellIndex])));
    }
    requireSimulationCondition(
        failures, minimumFabricEastAlignment > 0.995,
        "Flat zero-velocity uniform crust stabilizes strike perpendicular to lithosphereFabric gradient");
}

void runUnifiedKeelIsostasyAndGeothermAuditChecks(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 2U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableBolideBombardment = false;
    parameters.enableAtmosphere = false;

    // 8a. Bulk continental crust density (2,830 kg/m^3; Christensen & Mooney 1995; Rudnick & Gao 2003): Earth-like
    //     continental freeboard relative to a 4 km mature ocean, submerged/coastal continental shelves, Tibetan-scale
    //     collisional orogens, and surface iron inclusion in sub-Moho keel clamping.
    requireSimulationNear(failures, "Bulk continental crust reference density equals 2,830 kg/m^3",
                          planetColumns::referenceFelsicDensityKilogramsPerCubicMeter, 2830.0, 1.0e-12, "kg/m^3");
    auto freeboardColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, freeboardColumns.has_value(), "Continental freeboard fixture initializes");
    if (freeboardColumns) {
        const auto& grid = *freeboardColumns->grid;
        const std::uint32_t cellCount = freeboardColumns->columnCount();
        constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            setUniformThermalColumn(*freeboardColumns, cellIndex, 288.0, 1600.0, 95'000.0, 7'000.0, 0.0, 0.0);
            freeboardColumns->waterMassKilograms[cellIndex] =
                4'000.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
        }
        // Cell 0: mature ocean (7 km basalt, 95 km lid, 4 km ocean).
        // Cell 1: mature cratonic shield (30 km felsic + 7 km basalt, 170 km lid, 125 km sub-Moho keel).
        // Cell 2: thinned continental shelf (18 km felsic + 7 km basalt, 95 km lid, 0 keel).
        // Cell 3: collisional orogen (60 km felsic + 7 km basalt, 95 km lid, 0 keel).
        // Cell 4 & Cell 5: surface iron inclusion in crustThickness reduces effectiveSubMohoKeel symmetrically.
        setUniformThermalColumn(*freeboardColumns, 1U, 288.0, 1600.0, 170'000.0, 7'000.0, 30'000.0, 125'000.0);
        setUniformThermalColumn(*freeboardColumns, 2U, 288.0, 1600.0, 95'000.0, 7'000.0, 18'000.0, 0.0);
        setUniformThermalColumn(*freeboardColumns, 3U, 288.0, 1600.0, 95'000.0, 7'000.0, 60'000.0, 0.0);
        setUniformThermalColumn(*freeboardColumns, 4U, 288.0, 1600.0, 100'000.0, 10'000.0, 20'000.0, 80'000.0);
        setUniformThermalColumn(*freeboardColumns, 5U, 288.0, 1600.0, 100'000.0, 10'000.0, 20'000.0, 80'000.0);
        freeboardColumns->waterMassKilograms[1U] = 0.0;
        freeboardColumns->waterMassKilograms[2U] = 0.0;
        freeboardColumns->waterMassKilograms[3U] = 0.0;
        freeboardColumns->waterMassKilograms[4U] = 0.0;
        freeboardColumns->waterMassKilograms[5U] = 0.0;
        freeboardColumns->surfaceIronMassKilograms[5U] =
            10'000.0 * planetColumns::referenceIronDensityKilogramsPerCubicMeter * grid.cellAreasSquareMeters[5U];
        planetColumns::seedColumnStratigraphyFromBulkScalars(*freeboardColumns, 5U);
        planetColumns::computeColumnIsostasy(*freeboardColumns);

        // Cell 0 is a mature 95 km abyssal ocean (-4,750 m on Earth; here placed at -4,000 m reference datum), so a
        // Jordan-isopycnic 37 km cratonic shield (125 km depleted harzburgite keel) stands ~1.7-2.2 km above that
        // abyssal-anchored datum (equivalent to ~+0.9-1.4 km above a 65 km mean-ocean datum), while thinned 25 km
        // shelves sit near/below sea level and 67 km collisional orogens reach Himalayan elevations (~5.5-6.2 km).
        const double seaLevelMeters = freeboardColumns->elevationMeters[0U] + 4'000.0;
        const double shieldFreeboardMeters = freeboardColumns->elevationMeters[1U] - seaLevelMeters;
        const double shelfFreeboardMeters = freeboardColumns->elevationMeters[2U] - seaLevelMeters;
        const double orogenFreeboardMeters = freeboardColumns->elevationMeters[3U] - seaLevelMeters;
        requireSimulationCondition(
            failures,
            shieldFreeboardMeters > 1'500.0 && shieldFreeboardMeters < 2'300.0 && shelfFreeboardMeters > -700.0 &&
                shelfFreeboardMeters < 250.0 && orogenFreeboardMeters > 4'500.0 && orogenFreeboardMeters < 6'500.0,
            "Bulk 2,830 kg/m^3 continental density with isopycnic Jordan keel gives Earth-like shield relief, "
            "near-sea-level shelves, and Himalayan-scale orogens");

        const auto noIronGeometry = planetColumns::computeColumnLithosphereGeometry(*freeboardColumns, 4U);
        const auto withIronGeometry = planetColumns::computeColumnLithosphereGeometry(*freeboardColumns, 5U);
        requireSimulationNear(failures, "Surface iron reduces available sub-Moho keel space by exact iron thickness",
                              noIronGeometry.effectiveSubMohoKeelThicknessMeters -
                                  withIronGeometry.effectiveSubMohoKeelThicknessMeters,
                              10'000.0, 1.0e-6, "m");
        const auto noIronThermalProfile = planetColumns::computeColumnSubMohoThermalProfile(
            *freeboardColumns, 4U, noIronGeometry.totalCrustThicknessMeters);
        const auto withIronThermalProfile = planetColumns::computeColumnSubMohoThermalProfile(
            *freeboardColumns, 5U, withIronGeometry.totalCrustThicknessMeters);
        const double expectedIronElevationDropMeters =
            10'000.0 *
                (planetColumns::referenceIronDensityKilogramsPerCubicMeter -
                 planetColumns::referenceMantleDensityKilogramsPerCubicMeter) /
                planetColumns::referenceMantleDensityKilogramsPerCubicMeter +
            (withIronThermalProfile.netTotalThermalSubsidenceMeters -
             noIronThermalProfile.netTotalThermalSubsidenceMeters);
        requireSimulationNear(failures,
                              "ColumnIsostasy includes surface iron in both Airy buoyancy and sub-Moho keel ceiling",
                              freeboardColumns->elevationMeters[4U] - freeboardColumns->elevationMeters[5U],
                              expectedIronElevationDropMeters, 1.0e-3, "m");
    }

    // 8b. Unified thermal lid & sub-Moho keel geometry across all consumer modules (zero H_L + H_keel stacking) plus
    //     Burov & Diament (1995) Eq. 9 coupled-Moho lower-crust elastic thickness inclusion.
    auto unifiedColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, unifiedColumns.has_value(), "Unified geometry fixture initializes");
    if (unifiedColumns) {
        const std::uint32_t cellCount = unifiedColumns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            setUniformThermalColumn(*unifiedColumns, cellIndex, 270.0, 1660.0, 160'000.0, 7'000.0, 35'000.0, 118'000.0);
        }
        // Cell 0 has H_keel == H_L - H_crust (118 km); Cell 1 has oversized H_keel = 200 km at the same H_L = 160 km.
        // Every module must treat both identically with thermalLid = 160 km and effectiveSubMohoKeel = 118 km.
        setUniformThermalColumn(*unifiedColumns, 0U, 270.0, 1660.0, 160'000.0, 7'000.0, 35'000.0, 118'000.0);
        setUniformThermalColumn(*unifiedColumns, 1U, 270.0, 1660.0, 160'000.0, 7'000.0, 35'000.0, 200'000.0);
        // Cell 2 & Cell 3: thin 10 km hot ridge lid with 3 km vs 100 km keel (both clamp to 3 km sub-Moho, lid 10 km).
        setUniformThermalColumn(*unifiedColumns, 2U, 270.0, 1660.0, 10'000.0, 7'000.0, 0.0, 3'000.0);
        setUniformThermalColumn(*unifiedColumns, 3U, 270.0, 1660.0, 10'000.0, 7'000.0, 0.0, 100'000.0);
        // Cell 4: moderately cold craton where 623 K < T_Moho < 740 K so h_c < H_crust while Moho stays coupled.
        setUniformThermalColumn(*unifiedColumns, 4U, 270.0, 1660.0, 180'000.0, 7'000.0, 35'000.0, 130'000.0);
        // Cell 5 & Cell 6: active hot orogen (H_L = 90 km, 7 km basalt + 55 km felsic -> 28 km sub-Moho) with
        // H_keel = 28 km vs 150 km so non-zero lower-crust spreading diffusivity agrees identically (zero H_L +
        // H_keel).
        setUniformThermalColumn(*unifiedColumns, 5U, 285.0, 1680.0, 90'000.0, 7'000.0, 55'000.0, 28'000.0);
        setUniformThermalColumn(*unifiedColumns, 6U, 285.0, 1680.0, 90'000.0, 7'000.0, 55'000.0, 150'000.0);
        planetColumns::computeColumnIsostasy(*unifiedColumns);

        const auto geometryExact = planetColumns::computeColumnLithosphereGeometry(*unifiedColumns, 0U);
        const auto geometryOversized = planetColumns::computeColumnLithosphereGeometry(*unifiedColumns, 1U);
        requireSimulationNear(failures, "Unified geometry caps thermal lid strictly at H_L without stacking H_keel",
                              geometryOversized.thermalLithosphereThicknessMeters,
                              geometryExact.thermalLithosphereThicknessMeters, 1.0e-9, "m");
        requireSimulationNear(failures, "Unified geometry exact thermal lid matches H_L = 160 km",
                              geometryExact.thermalLithosphereThicknessMeters, 160'000.0, 1.0e-9, "m");
        requireSimulationNear(failures, "Unified geometry bounds effectiveSubMohoKeel strictly to H_L - H_crust",
                              geometryOversized.effectiveSubMohoKeelThicknessMeters,
                              geometryExact.effectiveSubMohoKeelThicknessMeters, 1.0e-9, "m");
        requireSimulationNear(failures, "Unified geometry exact effective sub-Moho keel matches 118 km",
                              geometryExact.effectiveSubMohoKeelThicknessMeters, 118'000.0, 1.0e-9, "m");
        requireSimulationNear(failures, "ColumnIsostasy elevation agrees identically for clamped sub-Moho keels",
                              unifiedColumns->elevationMeters[0U], unifiedColumns->elevationMeters[1U], 1.0e-9, "m");
        const double exactLithosphericPotential =
            planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(*unifiedColumns, 0U, 1660.0);
        const double oversizedLithosphericPotential =
            planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(*unifiedColumns, 1U, 1660.0);
        requireSimulationNear(failures, "ColumnLithosphericPotential agrees identically for clamped sub-Moho keels",
                              exactLithosphericPotential, oversizedLithosphericPotential,
                              1.0e-12 * std::abs(exactLithosphericPotential), "N/m");
        const double exactContinentalSupport =
            planetColumns::computeContinentalLithosphereSupportNewtonsPerMeter(*unifiedColumns, 0U);
        const double oversizedContinentalSupport =
            planetColumns::computeContinentalLithosphereSupportNewtonsPerMeter(*unifiedColumns, 1U);
        requireSimulationNear(failures, "ColumnContinentalSupport agrees identically for clamped sub-Moho keels",
                              exactContinentalSupport, oversizedContinentalSupport,
                              1.0e-12 * std::abs(exactContinentalSupport), "N/m");
        requireSimulationNear(
            failures, "ComputeSlabPullLoad agrees identically for clamped sub-Moho keels",
            columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*unifiedColumns, 0U),
            columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*unifiedColumns, 1U), 1.0e-6,
            "kg/m^2");
        requireSimulationNear(failures, "EffectiveElasticThickness agrees identically for clamped sub-Moho keels",
                              columnFlexure::computeEffectiveElasticThicknessMeters(*unifiedColumns, 0U),
                              columnFlexure::computeEffectiveElasticThicknessMeters(*unifiedColumns, 1U), 1.0e-9, "m");
        const double gravity = unifiedColumns->parameters.surfaceGravityMetersPerSecondSquared;
        constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
        const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);
        const double felsicFactor = 0.5 * gravity * felsicBuoyancyDensity;
        const auto spreadExact = columnTectonics::computeColumnLowerCrustSpreadingProperties(
            *unifiedColumns, 5U, gravity, felsicBuoyancyDensity, felsicFactor);
        const auto spreadOversized = columnTectonics::computeColumnLowerCrustSpreadingProperties(
            *unifiedColumns, 6U, gravity, felsicBuoyancyDensity, felsicFactor);
        requireSimulationCondition(failures, spreadExact.lowerCrustDiffusivitySquareMetersPerSecond > 1.0e-7,
                                   "Active hot 55 km orogen activates non-zero lower-crustal spreading diffusivity");
        requireSimulationNear(failures,
                              "Lower-crust spreading diffusivity agrees identically for clamped sub-Moho keels",
                              spreadExact.lowerCrustDiffusivitySquareMetersPerSecond,
                              spreadOversized.lowerCrustDiffusivitySquareMetersPerSecond,
                              1.0e-12 * spreadExact.lowerCrustDiffusivitySquareMetersPerSecond, "m^2/s");

        // Verify hot-ridge annealing in UpdatePlateBoundaryDamage uses unified H_L = 10 km, NOT H_L + H_keel = 110 km.
        auto damageColumns = *unifiedColumns;
        damageColumns.brittleDamage[0U] = 0.80;
        damageColumns.brittleDamage[2U] = 0.80;
        damageColumns.brittleDamage[3U] = 0.80;
        const std::vector<double> zeroEdgeStrainRate(damageColumns.edgeCount(), 0.0);
        columnTectonics::updateAdvectedPlateDamage(damageColumns, zeroEdgeStrainRate,
                                                   1.0e6 * chronology::secondsPerJulianYear, &workQueue);
        requireSimulationNear(
            failures, "UpdatePlateBoundaryDamage uses unified H_L without stacking H_keel onto thermal annealing lid",
            damageColumns.brittleDamage[2U], damageColumns.brittleDamage[3U], 1.0e-12, "dimensionless");
        requireSimulationCondition(
            failures, damageColumns.brittleDamage[3U] < 0.70 * damageColumns.brittleDamage[0U],
            "Thin 10 km ridge with oversized keel still receives hot-ridge thermal annealing under unified H_L");

        // Verify equilibrium lithosphere calculation supports mature craton roots up to 250 km.
        requireSimulationNear(
            failures, "Cratonic equilibrium thermal lithosphere equals H_crust + H_keel up to 250 km cap",
            columnThermal::computeColumnEquilibriumLithosphereThicknessMeters(1600.0, 42'000.0, 140'000.0), 182'000.0,
            1.0e-6, "m");
        requireSimulationNear(
            failures, "Cratonic equilibrium thermal lithosphere saturates cleanly at 250 km compensation depth",
            columnThermal::computeColumnEquilibriumLithosphereThicknessMeters(1600.0, 60'000.0, 200'000.0), 250'000.0,
            1.0e-6, "m");

        // Verify Burov & Diament (1995) Eq. 9 coupled-Moho lower-crust inclusion on cell 4 (623 K < T_Moho < 740 K).
        const auto cellFourSupport = planetColumns::computeContinentalBrittleSupport(*unifiedColumns, 4U);
        const double cellFourMohoKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
            270.0, 1660.0, 35'000.0, 42'000.0, 180'000.0, chronology::planetGenerationEnd.epochSeconds);
        const double cellFourCoupling =
            0.5 * (1.0 - std::tanh((cellFourMohoKelvin - columnFlexure::mohoMechanicalDecouplingMidpointKelvin) /
                                   columnFlexure::mohoMechanicalDecouplingWidthKelvin));
        const double cellFourDehydration = 130'000.0 / (130'000.0 + planetColumns::cratonicKeelStiffeningScaleMeters);
        const double cellFourDryFraction =
            1.0 - planetColumns::computePlanetarySurfaceHydrationFraction(*unifiedColumns, 270.0);
        const double cellFourMantleIsotherm =
            std::max(columnFlexure::oceanicElasticIsothermKelvin +
                         columnFlexure::dryPlanetaryLithosphereElasticIsothermBoostKelvin * cellFourDryFraction,
                     columnFlexure::oceanicElasticIsothermKelvin +
                         columnFlexure::dryCratonicKeelElasticIsothermBoostKelvin * cellFourDehydration);
        const double cellFourMantleElastic =
            138'000.0 *
            std::clamp((cellFourMantleIsotherm - cellFourMohoKelvin) / (1660.0 - cellFourMohoKelvin), 0.0, 1.0);
        const double cellFourLegacyDroppedLowerCrustElasticMeters =
            cellFourCoupling * (cellFourSupport.brittleCrustThicknessMeters + cellFourMantleElastic) +
            (1.0 - cellFourCoupling) * std::cbrt(std::pow(cellFourSupport.brittleCrustThicknessMeters, 3.0) +
                                                 std::pow(cellFourMantleElastic, 3.0));
        const double cellFourElasticThickness =
            columnFlexure::computeEffectiveElasticThicknessMeters(*unifiedColumns, 4U);
        requireSimulationCondition(
            failures,
            cellFourSupport.brittleCrustThicknessMeters < 40'000.0 && cellFourCoupling > 0.70 &&
                cellFourElasticThickness > cellFourLegacyDroppedLowerCrustElasticMeters + 1'500.0,
            "Burov & Diament (1995) coupled-Moho flexure includes competent cold lower crust [h_c, H_crust]");
    }

    // 8c. Cratonic keel lifecycle (Jordan 1978; Lee, Luffi & Chin 2011): modern cool Phanerozoic subduction arcs
    //     (T_m = 1,600 K) grow 0.0 m Archean keel while hot Archean differentiation (T_m = 1,850 K) builds a root.
    auto runArcKeelLifecycleCase = [&](double mantleTemperatureKelvin) -> std::pair<double, double> {
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        if (!columns) {
            return {0.0, 0.0};
        }
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            setUniformThermalColumn(*columns, cellIndex, 270.0, mantleTemperatureKelvin, 80'000.0, 7'000.0, 0.0, 0.0);
            columns->brittleDamage[cellIndex] = 0.0;
        }
        // Cell 0: subducting damaged overthickened oceanic slab; Neighbor: overriding mature felsic arc cell.
        const std::uint32_t overridingCell = grid.cellNeighborIndices[0U][0U];
        setUniformThermalColumn(*columns, 0U, 270.0, mantleTemperatureKelvin, 80'000.0, 14'000.0, 0.0, 0.0);
        columns->brittleDamage[0U] = 0.85;
        setUniformThermalColumn(*columns, overridingCell, 270.0, mantleTemperatureKelvin, 80'000.0, 7'000.0, 14'000.0,
                                0.0);
        planetColumns::computeColumnIsostasy(*columns);
        std::vector<core::Vector3Double> slabForces;
        double maximumSlabLoad = 0.0;
        columnTectonics::computeSlabPullForces(*columns, slabForces, maximumSlabLoad);
        const double felsicBeforeMeters = columns->felsicThicknessMeters[overridingCell];
        const double keelBeforeMeters = columns->cratonicKeelThicknessMeters[overridingCell];
        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, 0.5, workspace, summary, &workQueue);
        return {columns->felsicThicknessMeters[overridingCell] - felsicBeforeMeters,
                columns->cratonicKeelThicknessMeters[overridingCell] - keelBeforeMeters};
    };
    const auto [phanerozoicFelsicGainMeters, phanerozoicKeelGainMeters] = runArcKeelLifecycleCase(1600.0);
    const auto [archeanFelsicGainMeters, archeanKeelGainMeters] = runArcKeelLifecycleCase(1850.0);
    requireSimulationCondition(
        failures,
        phanerozoicFelsicGainMeters > 10.0 && phanerozoicKeelGainMeters == 0.0 && archeanFelsicGainMeters > 10.0 &&
            archeanKeelGainMeters > 2.5 * archeanFelsicGainMeters,
        "Cool Phanerozoic subduction arcs (1,600 K) grow 0 m Archean keel while hot Archean arcs (1,850 K) grow roots");

    // 8d. Thermal remelting eliminates zombie keels, enforces crust-vs-mantle lock-up separation, preserves exact
    //     dt -> 0+ continuity, and maintains < 0.1% step-splitting invariance across 1x vs 10x vs 100x subdivisions.
    const double halfMillionYearSeconds = 0.5e6 * chronology::secondsPerJulianYear;
    const double oneHundredThousandYearSeconds = 0.1e6 * chronology::secondsPerJulianYear;
    const double fiftyThousandYearSeconds = 5.0e4 * chronology::secondsPerJulianYear;
    const auto remeltedCraton = columnThermal::advanceColumnLithosphereAndKeelSmooth(
        200'000.0, 160'000.0, 35'000.0, 2250.0, 0.0, 1.0, halfMillionYearSeconds);
    const auto chilledCrustOverMagmaOcean = columnThermal::advanceColumnLithosphereAndKeelSmooth(
        2'000.0, 0.0, 7'000.0, 2250.0, 0.0, 1.0, halfMillionYearSeconds);
    const auto shallowCrustalMeltOverColdCraton = columnThermal::advanceColumnLithosphereAndKeelSmooth(
        180'000.0, 140'000.0, 35'000.0, 1600.0, 0.90, 0.0, halfMillionYearSeconds);
    const double survivingEffectiveSubMohoKeelMeters = planetColumns::computeEffectiveSubMohoKeelDepthMeters(
        shallowCrustalMeltOverColdCraton.cratonicKeelThicknessMeters,
        shallowCrustalMeltOverColdCraton.lithosphereThicknessMeters, 35'000.0);
    const auto moltenCrustWithoutSubMohoLid = columnThermal::advanceColumnLithosphereAndKeelSmooth(
        7'000.0, 0.0, 7'000.0, 1600.0, 1.0, 0.0, fiftyThousandYearSeconds);
    requireSimulationCondition(
        failures,
        remeltedCraton.cratonicKeelThicknessMeters < 1.0e-6 && remeltedCraton.lithosphereThicknessMeters <= 35'001.0 &&
            chilledCrustOverMagmaOcean.lithosphereThicknessMeters <= 7'001.0 &&
            shallowCrustalMeltOverColdCraton.cratonicKeelThicknessMeters == 140'000.0 &&
            survivingEffectiveSubMohoKeelMeters == 140'000.0 &&
            moltenCrustWithoutSubMohoLid.lithosphereThicknessMeters < 1'000.0,
        "Magma-ocean remelting eliminates zombie keels and blocks sub-Moho growth, shallow crustal melt preserves "
        "140 km effective sub-Moho keel at 500 kyr, and molten crust with H_L <= H_crust erodes toward 100 m");

    // Regression (a): dt = 0 s vs dt = 1 s continuity when H_keel > H_L - H_crust and mantle is partially molten.
    const auto zeroDurationUpdate =
        columnThermal::advanceColumnLithosphereAndKeelSmooth(100'000.0, 140'000.0, 35'000.0, 2060.0, 0.0, 0.70, 0.0);
    const auto oneSecondUpdate =
        columnThermal::advanceColumnLithosphereAndKeelSmooth(100'000.0, 140'000.0, 35'000.0, 2060.0, 0.0, 0.70, 1.0);
    requireSimulationCondition(
        failures,
        zeroDurationUpdate.lithosphereThicknessMeters == 100'000.0 &&
            zeroDurationUpdate.cratonicKeelThicknessMeters == 140'000.0 &&
            std::abs(oneSecondUpdate.lithosphereThicknessMeters - zeroDurationUpdate.lithosphereThicknessMeters) <
                1.0 &&
            std::abs(oneSecondUpdate.cratonicKeelThicknessMeters - zeroDurationUpdate.cratonicKeelThicknessMeters) <
                1.0,
        "advanceColumnLithosphereAndKeelSmooth is strictly continuous as dt -> 0+ with zero keel clamp jump");

    // Regression (b): 1x dt vs 10x (dt / 10) vs 100x (dt / 100) stepwise invariance (< 0.1% relative error).
    const auto evaluateSubdividedLithosphereStep =
        [](double initialLithosphereMeters, double initialKeelMeters, double crustMeters,
           double mantleTemperatureKelvin, double crustLiquidFraction, double mantleLiquidFraction,
           double totalDurationSeconds,
           std::uint32_t subdivisions) noexcept -> columnThermal::ColumnLithosphereThermalUpdate {
        columnThermal::ColumnLithosphereThermalUpdate state{
            .lithosphereThicknessMeters = initialLithosphereMeters,
            .cratonicKeelThicknessMeters = initialKeelMeters,
        };
        const double stepDurationSeconds = totalDurationSeconds / static_cast<double>(subdivisions);
        for (std::uint32_t stepIndex = 0U; stepIndex < subdivisions; ++stepIndex) {
            state = columnThermal::advanceColumnLithosphereAndKeelSmooth(
                state.lithosphereThicknessMeters, state.cratonicKeelThicknessMeters, crustMeters,
                mantleTemperatureKelvin, crustLiquidFraction, mantleLiquidFraction, stepDurationSeconds);
        }
        return state;
    };
    const auto checkStepSplittingInvariance = [&](double initialLithosphereMeters, double initialKeelMeters,
                                                  double crustMeters, double mantleTemperatureKelvin,
                                                  double crustLiquidFraction, double mantleLiquidFraction,
                                                  double totalDurationSeconds, const char* description) {
        const auto singleStep = evaluateSubdividedLithosphereStep(
            initialLithosphereMeters, initialKeelMeters, crustMeters, mantleTemperatureKelvin, crustLiquidFraction,
            mantleLiquidFraction, totalDurationSeconds, 1U);
        const auto tenSteps = evaluateSubdividedLithosphereStep(
            initialLithosphereMeters, initialKeelMeters, crustMeters, mantleTemperatureKelvin, crustLiquidFraction,
            mantleLiquidFraction, totalDurationSeconds, 10U);
        const auto hundredSteps = evaluateSubdividedLithosphereStep(
            initialLithosphereMeters, initialKeelMeters, crustMeters, mantleTemperatureKelvin, crustLiquidFraction,
            mantleLiquidFraction, totalDurationSeconds, 100U);
        const double lithosphereScale = std::max(hundredSteps.lithosphereThicknessMeters, 1.0);
        const double keelScale = std::max(hundredSteps.cratonicKeelThicknessMeters, 1.0);
        const double maximumLithosphereRelativeError =
            std::max(std::abs(singleStep.lithosphereThicknessMeters - hundredSteps.lithosphereThicknessMeters),
                     std::abs(tenSteps.lithosphereThicknessMeters - hundredSteps.lithosphereThicknessMeters)) /
            lithosphereScale;
        const double maximumKeelRelativeError =
            std::max(std::abs(singleStep.cratonicKeelThicknessMeters - hundredSteps.cratonicKeelThicknessMeters),
                     std::abs(tenSteps.cratonicKeelThicknessMeters - hundredSteps.cratonicKeelThicknessMeters)) /
            keelScale;
        requireSimulationCondition(
            failures, maximumLithosphereRelativeError < 1.0e-3 && maximumKeelRelativeError < 1.0e-3, description);
    };
    checkStepSplittingInvariance(
        150'000.0, 140'000.0, 35'000.0, 2060.0, 0.0, 0.70, oneHundredThousandYearSeconds,
        "advanceColumnLithosphereAndKeelSmooth stays < 0.1% step-splitting invariant at phi_m = 0.70 over 100 kyr");
    checkStepSplittingInvariance(
        35'200.0, 10'000.0, 35'000.0, 1600.0, 0.90, 0.0, fiftyThousandYearSeconds,
        "advanceColumnLithosphereAndKeelSmooth stays < 0.1% step-splitting invariant at phi_c = 0.90, phi_m = 0.0 over "
        "50 kyr");

    auto remeltThermalColumns = planetEvolution::initializePlanetColumns(parameters);
    if (remeltThermalColumns) {
        const std::uint32_t cellCount = remeltThermalColumns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            setUniformThermalColumn(*remeltThermalColumns, cellIndex, 280.0, 2300.0, 190'000.0, 7'000.0, 30'000.0,
                                    150'000.0);
        }
        const auto beforeRemelt = *remeltThermalColumns;
        const auto remeltStatus = columnThermal::evolveColumnThermal(
            *remeltThermalColumns,
            time::PhysicalInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(halfMillionYearSeconds)},
            },
            {}, &workQueue);
        const auto remeltVerified = planetColumns::verifyPlanetColumnStep(beforeRemelt, *remeltThermalColumns);
        requireSimulationCondition(
            failures,
            remeltStatus.has_value() && remeltVerified.has_value() &&
                remeltThermalColumns->cratonicKeelThicknessMeters[0U] < 1.0 &&
                remeltThermalColumns->lithosphereThicknessMeters[0U] < 45'000.0,
            "End-to-end evolveColumnThermal destroys zombie cratonic keels over a 2,300 K liquid magma ocean while "
            "conserving energy");
    }

    // 8e. Time-dependent ColumnGeotherm radiogenic heat production matches column-thermal/fn/RadiogenicHeat.hpp to
    //     machine precision across planetary age and propagates into Moho temperature, brittle support, and flexure.
    constexpr double presentAgeSeconds = chronology::planetGenerationEnd.epochSeconds;
    constexpr double middleAgeSeconds = 2.5e9 * chronology::secondsPerJulianYear;
    constexpr double earlyAgeSeconds = 0.0;
    const auto referenceVolumetricPowerAtAge = [](double ageSeconds) noexcept -> double {
        constexpr double probeDurationSeconds = 1.0;
        const double specificPowerWattsPerKilogram =
            columnThermal::integrateRadiogenicSpecificEnergyOverDurationJoulesPerKilogram(
                thermodynamics::felsicEquationOfState.radiogenicIsotopes,
                thermodynamics::felsicEquationOfState.radiogenicReferenceAgeSeconds, ageSeconds, probeDurationSeconds) /
            probeDurationSeconds;
        return specificPowerWattsPerKilogram * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    };
    const double earlyGeothermHeat =
        planetColumns::computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(earlyAgeSeconds);
    const double middleGeothermHeat =
        planetColumns::computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(middleAgeSeconds);
    const double presentGeothermHeat =
        planetColumns::computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(presentAgeSeconds);
    requireSimulationNear(failures, "ColumnGeotherm radiogenic power matches column-thermal at 0 Gyr",
                          earlyGeothermHeat, referenceVolumetricPowerAtAge(earlyAgeSeconds), 1.0e-18, "W/m^3");
    requireSimulationNear(failures, "ColumnGeotherm radiogenic power matches column-thermal at 2.5 Gyr",
                          middleGeothermHeat, referenceVolumetricPowerAtAge(middleAgeSeconds), 1.0e-18, "W/m^3");
    requireSimulationNear(failures, "ColumnGeotherm radiogenic power matches column-thermal at 4.568 Gyr",
                          presentGeothermHeat, referenceVolumetricPowerAtAge(presentAgeSeconds), 1.0e-18, "W/m^3");
    requireSimulationCondition(failures,
                               earlyGeothermHeat > 4.0 * presentGeothermHeat &&
                                   earlyGeothermHeat > middleGeothermHeat && middleGeothermHeat > presentGeothermHeat &&
                                   presentGeothermHeat > 0.0,
                               "ColumnGeotherm felsic radiogenic heat decays monotonically with planetary age");
    if (unifiedColumns) {
        const double earlyMohoKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
            270.0, 1660.0, 35'000.0, 42'000.0, 160'000.0, earlyAgeSeconds);
        const double presentMohoKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
            270.0, 1660.0, 35'000.0, 42'000.0, 160'000.0, presentAgeSeconds);
        const auto earlySupport = planetColumns::computeContinentalBrittleSupport(*unifiedColumns, 0U, earlyAgeSeconds);
        const auto presentSupport =
            planetColumns::computeContinentalBrittleSupport(*unifiedColumns, 0U, presentAgeSeconds);
        const double earlyElasticMeters =
            columnFlexure::computeEffectiveElasticThicknessMeters(*unifiedColumns, 4U, -1.0, -1.0, earlyAgeSeconds);
        const double presentElasticMeters =
            columnFlexure::computeEffectiveElasticThicknessMeters(*unifiedColumns, 4U, -1.0, -1.0, presentAgeSeconds);
        requireSimulationCondition(failures,
                                   earlyMohoKelvin > presentMohoKelvin + 50.0 &&
                                       earlySupport.integratedSupportForceNewtonsPerMeter <
                                           presentSupport.integratedSupportForceNewtonsPerMeter &&
                                       earlyElasticMeters < presentElasticMeters,
                                   "Early-Earth radiogenic enrichment heats Moho, reduces brittle support, and thins "
                                   "continental elastic core");
    }
}

} // namespace

int runColumnGeodynamicsAuditTests() {
    int failures = 0;
    core::WorkQueue workQueue(4U);
    runMantleAuditChecks(failures, workQueue);
    runLevelSixScalarMultigridAuditChecks(failures, workQueue);
    runFlexureAuditChecks(failures, workQueue);
    runTectonicsAndMagmatismAuditChecks(failures, workQueue);
    runRigidPlateMultigridAuditChecks(failures, workQueue);
    runColumnDeformationFieldAuditChecks(failures);
    runUnifiedKeelIsostasyAndGeothermAuditChecks(failures, workQueue);
    return failures;
}

} // namespace derivean::simulation::test
