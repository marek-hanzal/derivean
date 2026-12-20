// Cohesive parallel unified visco-plastic Picard thin-viscous-sheet plate velocity solver (~575 lines): solves
// spherical plate balance (England & McKenzie 1982; Moresi & Solomatov 1998; Tackley 2000; Stadler et al. 2010;
// Mallard et al. 2016) self-consistently via warm-started adaptively damped Picard iterations with two-level
// rigid-plate preconditioning, Killing-invariant edge strain rate, advected fractal fabric yield modulation, L-stable
// Kaus (2010) theta = 1.0 GPE stabilization, mid-Picard live slab-pull & Stokes slab-drag coupling, exact NNR
// projection, and CFL bounds.
#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/NoNetRotationProjection.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct PlateVelocitySolveOutput {
    std::vector<core::Vector3Double> plateVelocity3dMetersPerSecond;
    std::vector<double> edgeNormalVelocityMetersPerSecond;
    std::vector<double> edgeTectonicStrainRatePerSecond;
    std::vector<double> edgePlasticStrainRatePerSecond;
    std::vector<double> edgeYieldFraction;
    std::vector<double> edgeRiftOpeningFactor;
    std::vector<double> edgeEffectiveStressPascals;
    std::uint32_t solverIterations = 0U;
    double finalLinearRelativeResidual = 0.0;
    double finalMaximumLogViscosityChange = 0.0;
    double maximumTensileStressPascals = 0.0;
    double maximumPlateSpeedMetersPerSecond = 0.0;
    double maximumCellFluxRatePerSecond = 0.0;
};

// Solves the unified visco-plastic thin-viscous-sheet spherical plate balance (England & McKenzie 1982; Moresi &
// Solomatov 1998; Tackley 2000; Mallard et al. 2016) over warm-started Picard iterations using the matrix-free
// two-level rigid-plate-preconditioned 2D-tangent PCG solver:
//   (eta_asth / H_asth) A_i v_i + sum_e (8/3 * eta_eff(eps_dot, D_e) * H_L * L_e / d_e) (v_i.t_ij + v_j.t_ji) t_ij
//       = (eta_asth / H_asth) A_i v_m,i + b_GPE,i + b_slab,i
// Strictly SPD on every Picard pass, rigid-rotation invariant on S^2, and bitwise 1T == NT deterministic.
[[nodiscard]] inline PlateVelocitySolveOutput solveThinViscousSheetPlateVelocity(
    const planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> slabPullForcesNewtons,
    double durationSeconds = 0.0, core::WorkQueue* workQueue = nullptr,
    planetColumns::PlanetColumns* mutableColumnsForLiveSlabRefresh = nullptr,
    std::span<const double> slabDragStiffnessNewtonsSecondsPerMeter = {}) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    const std::size_t edgeChunkCount =
        planetColumns::computeDeterministicChunkCount(edgeCount, planetColumns::deterministicEdgeChunkSize);

    // 1. Common-depth Pratt mantle temperature reference for exact positive GPE (Turcotte & Schubert Eq. 6.382).
    const double referenceMantleTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.mantleTemperatureKelvin, 1600.0, workQueue);

    std::vector<double> columnGpe(cellCount, 0.0);
    std::vector<double> columnGpeStiffness(cellCount, 0.0);
    std::vector<double> cellDragStiffness(cellCount, 0.0);
    std::vector<double> cellTotalDragStiffness(cellCount, 0.0);
    std::vector<double> cellSolidFraction(cellCount, 0.0);
    std::vector<double> cellBrittleThickness(cellCount, 0.0);
    std::vector<core::Vector3Double> baseRightHandSideNoSlab(cellCount);
    columnFracture::MembraneSolverWorkspace workspace{};
    workspace.initializeGeometry(grid);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double solidFraction =
                    1.0 - columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[columnIndex]);
                cellSolidFraction[columnIndex] = solidFraction;
                cellBrittleThickness[columnIndex] = columnFracture::computeBrittleLithosphereThicknessMeters(
                    columns.lithosphereThicknessMeters[columnIndex], columns.surfaceTemperatureKelvin[columnIndex],
                    columns.mantleTemperatureKelvin[columnIndex], columns.surfaceLiquidFraction[columnIndex]);
                columnGpe[columnIndex] = planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(
                    columns, columnIndex, referenceMantleTemperature, true);
                columnGpeStiffness[columnIndex] =
                    planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, columnIndex, true);

                const double asthenosphereViscosity = columnMantle::computeAsthenosphereViscosityPascalSeconds(
                    columns.mantleTemperatureKelvin[columnIndex]);
                cellDragStiffness[columnIndex] =
                    (asthenosphereViscosity / columnMantle::asthenosphereChannelThicknessMeters) *
                    grid.cellAreasSquareMeters[columnIndex];

                const auto& east = grid.cellEastTangents[columnIndex];
                const auto& north = grid.cellNorthTangents[columnIndex];
                workspace.displacementMeters[columnIndex] =
                    core::addVectors(core::scaleVector(east, columns.plateVelocityEastMetersPerSecond[columnIndex]),
                                     core::scaleVector(north, columns.plateVelocityNorthMetersPerSecond[columnIndex]));
            }
        });

    // Assemble basal mantle drag + solid-weighted GPE gradient once (constant across Picard iterations).
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& east = grid.cellEastTangents[cellIndex];
                const auto& north = grid.cellNorthTangents[cellIndex];
                const core::Vector3Double mantleVelocity =
                    core::addVectors(core::scaleVector(east, columns.mantleVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(north, columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
                core::Vector3Double force = core::scaleVector(mantleVelocity, cellDragStiffness[cellIndex]);

                const double solidWeight = cellSolidFraction[cellIndex];
                if (solidWeight > 1.0e-4) {
                    const double potentialSelf = columnGpe[cellIndex];
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        const auto& edge = grid.edges[edgeIndex];
                        const bool isFirst = (edge.firstCellIndex == cellIndex);
                        const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                        const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                        const double gpePushNewtons =
                            0.5 * solidWeight * (potentialSelf - columnGpe[neighborIndex]) * edge.edgeLengthMeters;
                        force = core::addVectors(force, core::scaleVector(tangent, gpePushNewtons));
                    }
                }
                baseRightHandSideNoSlab[cellIndex] = force;
            }
        });

    const auto assembleRightHandSideWithSlabPull = [&](std::span<const core::Vector3Double> activeSlabPullForces,
                                                       std::span<const double> activeSlabDragStiffness) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    core::Vector3Double force = baseRightHandSideNoSlab[cellIndex];
                    const double solidWeight = cellSolidFraction[cellIndex];
                    double slabDrag = 0.0;
                    if (solidWeight > 1.0e-4) {
                        if (cellIndex < activeSlabPullForces.size()) {
                            force = core::addVectors(force,
                                                     core::scaleVector(activeSlabPullForces[cellIndex], solidWeight));
                        }
                        if (cellIndex < activeSlabDragStiffness.size()) {
                            slabDrag = solidWeight * activeSlabDragStiffness[cellIndex];
                        }
                    }
                    cellTotalDragStiffness[cellIndex] = cellDragStiffness[cellIndex] + slabDrag;
                    const auto& normal = grid.cellDirections[cellIndex];
                    workspace.rightHandSideNewtons[cellIndex] =
                        core::subtractVectors(force, core::scaleVector(normal, core::computeDotProduct(force, normal)));
                }
            });
        // Balance net global driving torque before PCG so asymmetric one-sided slab pull cannot spin S^2.
        removeNetRigidRotationOnSphere(grid, cellTotalDragStiffness, workspace.rightHandSideNewtons, true, workQueue);
    };
    assembleRightHandSideWithSlabPull(slabPullForcesNewtons, slabDragStiffnessNewtonsSecondsPerMeter);

    // 2. Precompute per-edge static visco-plastic rheology properties (intact viscosity, Reuss shear-zone floor,
    //    damaged yield stress, and L-stable Kaus, Muhlhaus & May 2010 theta = 1.0 implicit GPE stabilization weights).
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double stabilizationDurationSeconds = std::max(0.0, durationSeconds);

    std::vector<double> edgeMeanSolid(edgeCount, 0.0);
    std::vector<double> edgeMeanLithosphere(edgeCount, 0.0);
    std::vector<double> edgeMeanBrittle(edgeCount, 0.0);
    std::vector<double> edgeIntactViscosity(edgeCount, 0.0);
    std::vector<double> edgeDamagedViscosity(edgeCount, 0.0);
    std::vector<double> edgeFaultFloorViscosity(edgeCount, 0.0);
    std::vector<double> edgeYieldStressPascals(edgeCount, 0.0);
    std::vector<double> edgeSeedDamage(edgeCount, 0.0);
    std::vector<double> edgeThickenedCrustWeight(edgeCount, 0.0);
    std::vector<double> edgeMaximumGpeStiffness(edgeCount, 0.0);
    std::vector<double> edgeGeometryFactor(edgeCount, 0.0);

    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t first = edge.firstCellIndex;
                const std::uint32_t second = edge.secondCellIndex;

                const double meanSolid = 0.5 * (cellSolidFraction[first] + cellSolidFraction[second]);
                const double meanLithosphere =
                    0.5 * (columns.lithosphereThicknessMeters[first] + columns.lithosphereThicknessMeters[second]);
                const double meanBrittle = 0.5 * (cellBrittleThickness[first] + cellBrittleThickness[second]);
                const double meanKeel =
                    0.5 * (columns.cratonicKeelThicknessMeters[first] + columns.cratonicKeelThicknessMeters[second]);
                const double meanFelsic =
                    0.5 * (columns.felsicThicknessMeters[first] + columns.felsicThicknessMeters[second]);

                const double cratonFactor = computeCratonViscosityFactor(meanKeel, meanFelsic);
                const double edgeFaultRatio = computeEdgeFaultViscosityRatio(edge.centerDistanceMeters);
                const double advectedPairDamage =
                    std::sqrt(std::max(0.0, columns.brittleDamage[first] * columns.brittleDamage[second]));
                const double seedDamage = std::clamp(std::max(columns.edgeDamage[edgeIndex], advectedPairDamage), 0.0,
                                                     columnFracture::maximumDamageValue);
                const double intactFraction = std::clamp(1.0 - seedDamage, 0.0, 1.0);

                const double intactViscosity = intactLithosphereViscosityPascalSeconds * cratonFactor;
                const double faultFloorViscosity = intactLithosphereViscosityPascalSeconds * edgeFaultRatio;
                const double damagedViscosity =
                    intactLithosphereViscosityPascalSeconds *
                    (intactFraction * intactFraction * (cratonFactor - edgeFaultRatio) + edgeFaultRatio);

                // Pressure-limited Byerlee/Tackley yield stress modulated by advected multi-octave fractal
                // lithospheric fabric (Turcotte 1989; Scholz 2002), Lenardic (2003) intact-craton strengthening, and
                // Lavier (2000) plastic strain-weakening damage degradation.
                const double meanOverburdenPascals =
                    0.5 * planetColumns::referenceMantleDensityKilogramsPerCubicMeter * gravity * meanBrittle;
                const double advectedFabric =
                    0.5 * (columns.lithosphereFabric[first] + columns.lithosphereFabric[second]);
                const double fractalStrengthFactor =
                    std::clamp(1.0 + fractalFabricYieldStrengthAmplitude * advectedFabric, 0.55, 1.55);
                const double baseYieldPascals =
                    (tectonicEffectiveYieldCohesionPascals +
                     tectonicEffectiveYieldSaturationPascals *
                         (meanOverburdenPascals /
                          (meanOverburdenPascals + tectonicEffectiveYieldOverburdenScalePascals))) *
                    fractalStrengthFactor;
                const double interiorKeel =
                    std::min(columns.cratonicKeelThicknessMeters[first], columns.cratonicKeelThicknessMeters[second]);
                const double keelFraction = interiorKeel / (interiorKeel + cratonicSutureKeelScaleMeters);
                const double cratonYieldMultiplier =
                    1.0 + cratonicYieldStiffeningFactor * (keelFraction * keelFraction) * intactFraction;
                const double yieldStressPascals =
                    baseYieldPascals * cratonYieldMultiplier * (1.0 - damageYieldWeakeningFraction * seedDamage);

                // Stabilize ANY thickened basalt plateau (> 7 km) or felsic orogen across steep cliff edges (using
                // endpoint maximum rather than arithmetic average) so L-stable Kaus, Muhlhaus & May (2010) theta = 1.0
                // implicit GPE stabilization eliminates period-2 gravity-current bouncing completely while leaving
                // normal <= 7 km oceanic subduction trenches unglued.
                const double excessFirst =
                    std::max(0.0, columns.basaltThicknessMeters[first] - equilibriumRidgeBasaltThicknessMeters) +
                    columns.felsicThicknessMeters[first];
                const double excessSecond =
                    std::max(0.0, columns.basaltThicknessMeters[second] - equilibriumRidgeBasaltThicknessMeters) +
                    columns.felsicThicknessMeters[second];
                const double maximumExcessCrustMeters = std::max(excessFirst, excessSecond);

                edgeMeanSolid[edgeIndex] = meanSolid;
                edgeMeanLithosphere[edgeIndex] = meanLithosphere;
                edgeMeanBrittle[edgeIndex] = meanBrittle;
                edgeIntactViscosity[edgeIndex] = intactViscosity;
                edgeDamagedViscosity[edgeIndex] = damagedViscosity;
                edgeFaultFloorViscosity[edgeIndex] = faultFloorViscosity;
                edgeYieldStressPascals[edgeIndex] = yieldStressPascals;
                edgeSeedDamage[edgeIndex] = seedDamage;
                edgeThickenedCrustWeight[edgeIndex] =
                    maximumExcessCrustMeters / (maximumExcessCrustMeters + gpeStabilizationExcessCrustHalfScaleMeters);
                edgeMaximumGpeStiffness[edgeIndex] = std::max(columnGpeStiffness[first], columnGpeStiffness[second]);
                edgeGeometryFactor[edgeIndex] = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            }
        });

    // 3. Warm-started visco-plastic Picard loop (Tackley 2000; Moresi & Solomatov 1998; Stadler et al. 2010).
    std::vector<double> edgeEffectiveViscosity(edgeDamagedViscosity);
    std::vector<double> edgeEffectiveYieldFraction(edgeSeedDamage);
    std::vector<double> edgeViscousStiffness(edgeCount, 0.0);
    std::vector<double> edgeStrainRatePerSecond(edgeCount, 0.0);
    std::vector<double> edgePlasticStrainRatePerSecond(edgeCount, 0.0);
    std::vector<double> edgeNormalVelocityMetersPerSecond(edgeCount, 0.0);
    std::vector<double> edgeRiftOpeningFactor(edgeCount, 0.0);
    std::vector<double> edgeEffectiveStressPascals(edgeCount, 0.0);
    std::vector<double> intactCellVorticityPerSecond;
    std::vector<double> chunkMaximumLogViscosityChange(edgeChunkCount, 0.0);
    std::vector<core::Vector3Double> refreshedSlabPullForces;
    std::vector<double> refreshedSlabDragStiffness;

    const std::uint32_t effectiveMaximumIterations =
        std::max(maximumPlateVelocitySolverIterations,
                 static_cast<std::uint32_t>(std::ceil(2.0 * std::sqrt(static_cast<double>(cellCount)))));
    constexpr double intermediatePicardSolverTolerance = 5.0e-3;
    constexpr double activeCollisionVelocityScale = 0.005 / chronology::secondsPerJulianYear;
    constexpr double initialPicardLogRelaxationWeight = 0.75;
    constexpr double dampedPicardLogRelaxationWeight = 0.50;
    constexpr double oscillatingPicardLogRelaxationWeight = 0.35;

    std::uint32_t totalSolverIterations = 0U;
    std::uint32_t consecutiveConvergedVelocityPasses = 0U;
    double finalLinearRelativeResidual = 0.0;
    double finalMaximumLogViscosityChange = 0.0;
    double previousGlobalMaximumLogChange = 1.0e30;
    double maximumTensileStressPascals = 0.0;
    std::vector<core::Vector3Double> previousPicardVelocity(cellCount, core::Vector3Double{});
    std::vector<double> chunkVelocityDifferenceSquared(cellChunkCount, 0.0);
    std::vector<double> chunkVelocityNormSquared(cellChunkCount, 0.0);
    std::vector<double> chunkMaximumTensileStress(edgeChunkCount, 0.0);
    const std::uint32_t iterationCount = std::max(1U, viscoPlasticPicardIterationCount);

    for (std::uint32_t picardIteration = 0U; picardIteration < iterationCount; ++picardIteration) {
        const bool isFinalPicardPass = (picardIteration + 1U == iterationCount);
        const double solveTolerance =
            isFinalPicardPass ? plateVelocitySolverRelativeTolerance : intermediatePicardSolverTolerance;

        planetColumns::dispatchDeterministicChunks(
            edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const double meanSolid = edgeMeanSolid[edgeIndex];
                    const double intactFraction = std::clamp(1.0 - edgeEffectiveYieldFraction[edgeIndex], 0.0, 1.0);
                    const double stabilizationGate =
                        std::max(intactFraction * intactFraction, edgeThickenedCrustWeight[edgeIndex]);
                    // L-stable backward-Euler Kaus, Muhlhaus & May (2010) theta = 1.0 free-surface GPE stabilization
                    // (strictly monotone amplification G = 1 / (1 + lambda) in (0, 1); eliminates theta = 0.5 period-2
                    // gravity-current ringing across steep arc/orogen margins at both 1 Myr and 5 Myr step sizes).
                    const double gpeStabilizationViscosityMeters = stabilizationDurationSeconds * meanSolid *
                                                                   stabilizationGate *
                                                                   edgeMaximumGpeStiffness[edgeIndex];
                    edgeViscousStiffness[edgeIndex] =
                        ((8.0 / 3.0) * edgeEffectiveViscosity[edgeIndex] * meanSolid * edgeMeanLithosphere[edgeIndex] +
                         gpeStabilizationViscosityMeters) *
                        edgeGeometryFactor[edgeIndex];
                }
            });

        const auto report = columnFracture::solveMatrixFreeMembraneEquilibrium(
            grid, cellTotalDragStiffness, edgeViscousStiffness, workspace, effectiveMaximumIterations, solveTolerance,
            workQueue, edgeEffectiveYieldFraction, true);
        totalSolverIterations += report.iterations;
        finalLinearRelativeResidual = report.relativeResidual;

        // Guard CFL overflow and project into exact area-weighted NNR frame before evaluating Killing-invariant strain.
        planetColumns::dispatchDeterministicChunks(
            cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    auto& velocity = workspace.displacementMeters[cellIndex];
                    const double speed = core::computeVectorLength(velocity);
                    if (speed > maximumNumericalPlateSpeedMetersPerSecond) {
                        velocity = core::scaleVector(velocity, maximumNumericalPlateSpeedMetersPerSecond / speed);
                    }
                }
            });
        removeNetRigidRotationOnSphere(grid, grid.cellAreasSquareMeters, workspace.displacementMeters, false,
                                       workQueue);

        planetColumns::dispatchDeterministicChunks(
            cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                double localDifferenceSquared = 0.0;
                double localNormSquared = 0.0;
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const auto& current = workspace.displacementMeters[cellIndex];
                    const auto& previous = previousPicardVelocity[cellIndex];
                    const auto difference = core::subtractVectors(current, previous);
                    localDifferenceSquared += core::computeDotProduct(difference, difference);
                    localNormSquared += core::computeDotProduct(current, current);
                    previousPicardVelocity[cellIndex] = current;
                }
                chunkVelocityDifferenceSquared[chunkIndex] = localDifferenceSquared;
                chunkVelocityNormSquared[chunkIndex] = localNormSquared;
            });
        double totalVelocityDifferenceSquared = 0.0;
        double totalVelocityNormSquared = 0.0;
        for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
            totalVelocityDifferenceSquared += chunkVelocityDifferenceSquared[chunkIndex];
            totalVelocityNormSquared += chunkVelocityNormSquared[chunkIndex];
        }
        const double relativeVelocityChange =
            totalVelocityNormSquared > 0.0 ? std::sqrt(totalVelocityDifferenceSquared / totalVelocityNormSquared) : 0.0;

        computeIntactWeightedCellVorticityPerSecond(grid, workspace.displacementMeters, edgeEffectiveYieldFraction,
                                                    intactCellVorticityPerSecond, workQueue);

        const double picardLogRelaxationWeight =
            (picardIteration < 6U) ? initialPicardLogRelaxationWeight
                                   : ((previousGlobalMaximumLogChange < 1.0e20 &&
                                       finalMaximumLogViscosityChange > 0.95 * previousGlobalMaximumLogChange)
                                          ? oscillatingPicardLogRelaxationWeight
                                          : dampedPicardLogRelaxationWeight);

        planetColumns::dispatchDeterministicChunks(
            edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                double localMaximumLogChange = 0.0;
                double localMaximumTensileStress = 0.0;
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = grid.edges[edgeIndex];
                    const std::uint32_t firstCell = edge.firstCellIndex;
                    const std::uint32_t secondCell = edge.secondCellIndex;
                    const double velocityFromFirst =
                        core::computeDotProduct(workspace.displacementMeters[firstCell], edge.outwardTangentFromFirst);
                    const double velocityFromSecond = core::computeDotProduct(workspace.displacementMeters[secondCell],
                                                                              edge.outwardTangentFromSecond);
                    const double normalVelocity = 0.5 * (velocityFromFirst - velocityFromSecond);
                    edgeNormalVelocityMetersPerSecond[edgeIndex] = normalVelocity;

                    const double edgeConvergence = velocityFromFirst + velocityFromSecond;
                    const double normalStrainRate =
                        std::abs(edgeConvergence) / std::max(edge.centerDistanceMeters, 1.0);
                    const double strainRate = computeKillingInvariantEdgeStrainRatePerSecond(
                        grid, edgeIndex, workspace.displacementMeters, intactCellVorticityPerSecond, normalStrainRate);
                    edgeStrainRatePerSecond[edgeIndex] = strainRate;

                    const double intactViscosity = edgeIntactViscosity[edgeIndex];
                    const double faultFloorViscosity = edgeFaultFloorViscosity[edgeIndex];
                    const double yieldStressPascals = edgeYieldStressPascals[edgeIndex];
                    const double meanSolid = edgeMeanSolid[edgeIndex];
                    const double currentViscosity = edgeEffectiveViscosity[edgeIndex];
                    const double actualStressPascals = 2.0 * currentViscosity * meanSolid * strainRate;
                    double targetViscosity = intactViscosity;
                    double plasticStrainRate = 0.0;

                    if (meanSolid > 0.25 && edgeMeanBrittle[edgeIndex] > 1.0 && strainRate > 1.0e-22) {
                        const double intactTrialStressPascals = 2.0 * intactViscosity * meanSolid * strainRate;
                        if (intactTrialStressPascals > yieldStressPascals) {
                            targetViscosity = std::clamp(yieldStressPascals / (2.0 * meanSolid * strainRate),
                                                         faultFloorViscosity, intactViscosity);
                            // Accumulate plastic damage only on edges genuinely loaded onto the yield surface
                            // (zero spurious strain on abandoned faults locking back to intact viscosity).
                            if (actualStressPascals >= 0.90 * yieldStressPascals) {
                                plasticStrainRate =
                                    strainRate * std::max(0.0, 1.0 - currentViscosity / std::max(intactViscosity, 1.0));
                            }
                        }
                    }

                    const double logChange =
                        std::abs(std::log(std::max(targetViscosity, 1.0) / std::max(currentViscosity, 1.0)));
                    localMaximumLogChange = std::max(localMaximumLogChange, logChange);

                    if (!isFinalPicardPass) {
                        const double updatedViscosity =
                            std::exp((1.0 - picardLogRelaxationWeight) * std::log(std::max(currentViscosity, 1.0)) +
                                     picardLogRelaxationWeight * std::log(std::max(targetViscosity, 1.0)));
                        edgeEffectiveViscosity[edgeIndex] =
                            std::clamp(updatedViscosity, faultFloorViscosity, intactViscosity);
                        const double yieldedRatio =
                            1.0 - edgeEffectiveViscosity[edgeIndex] / std::max(intactViscosity, 1.0);
                        edgeEffectiveYieldFraction[edgeIndex] =
                            std::clamp(yieldedRatio, 0.0, columnFracture::maximumDamageValue);
                    } else {
                        edgePlasticStrainRatePerSecond[edgeIndex] = plasticStrainRate;
                        edgeEffectiveStressPascals[edgeIndex] = actualStressPascals;
                        const double edgeDivergence = std::max(0.0, -edgeConvergence);
                        if (edgeDivergence > 0.0) {
                            localMaximumTensileStress = std::max(localMaximumTensileStress, actualStressPascals);
                        }
                        const double boundaryWeakness = edgeEffectiveYieldFraction[edgeIndex];
                        if (edgeDivergence > 0.0 && boundaryWeakness > 0.1) {
                            const double divergenceRatio =
                                edgeDivergence / (edgeDivergence + activeCollisionVelocityScale);
                            edgeRiftOpeningFactor[edgeIndex] =
                                std::clamp((boundaryWeakness * boundaryWeakness) * divergenceRatio, 0.0, 1.0);
                        } else {
                            edgeRiftOpeningFactor[edgeIndex] = 0.0;
                        }
                    }
                }
                chunkMaximumLogViscosityChange[chunkIndex] = localMaximumLogChange;
                chunkMaximumTensileStress[chunkIndex] = localMaximumTensileStress;
            });

        double globalMaximumLogChange = 0.0;
        for (const double value : chunkMaximumLogViscosityChange) {
            globalMaximumLogChange = std::max(globalMaximumLogChange, value);
        }
        previousGlobalMaximumLogChange = finalMaximumLogViscosityChange;
        finalMaximumLogViscosityChange = globalMaximumLogChange;

        if (isFinalPicardPass) {
            for (const double value : chunkMaximumTensileStress) {
                maximumTensileStressPascals = std::max(maximumTensileStressPascals, value);
            }
            break;
        }

        // Engage newly yielded subduction trenches mid-Picard so trench slab pull acts without 1-step phase lag.
        if (mutableColumnsForLiveSlabRefresh != nullptr && picardIteration == 1U) {
            planetColumns::dispatchDeterministicChunks(
                cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const auto& velocity = workspace.displacementMeters[cellIndex];
                        mutableColumnsForLiveSlabRefresh->plateVelocityEastMetersPerSecond[cellIndex] =
                            core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
                        mutableColumnsForLiveSlabRefresh->plateVelocityNorthMetersPerSecond[cellIndex] =
                            core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
                    }
                });
            double refreshedMaximumSlabLoad = 0.0;
            computeSlabPullForces(*mutableColumnsForLiveSlabRefresh, refreshedSlabPullForces, refreshedMaximumSlabLoad,
                                  workQueue, edgeEffectiveYieldFraction, &refreshedSlabDragStiffness);
            assembleRightHandSideWithSlabPull(refreshedSlabPullForces, refreshedSlabDragStiffness);
            continue;
        }

        // Skip intermediate passes once either viscosity converged globally OR global L2 velocity converged (< 0.2%)
        // across two consecutive damped passes (prevents wasting passes on a single isolated flip-flopping edge).
        if (picardIteration >= 4U && relativeVelocityChange < 2.0e-3) {
            ++consecutiveConvergedVelocityPasses;
        } else {
            consecutiveConvergedVelocityPasses = 0U;
        }
        const bool nonlinearConverged = (globalMaximumLogChange < 0.02) || (consecutiveConvergedVelocityPasses >= 2U);
        if (nonlinearConverged && picardIteration + 2U < iterationCount &&
            (mutableColumnsForLiveSlabRefresh == nullptr || picardIteration >= 3U)) {
            picardIteration = iterationCount - 2U;
        }
    }

    // 4. Gather maximum plate speed and exact per-cell CFL outflow/inflow flux rates in deterministic chunk order.
    std::vector<double> chunkMaximumSpeed(cellChunkCount, 0.0);
    std::vector<double> chunkMaximumFluxRate(cellChunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumSpeed = 0.0;
            double localMaximumFluxRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                localMaximumSpeed =
                    std::max(localMaximumSpeed, core::computeVectorLength(workspace.displacementMeters[cellIndex]));

                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double outflowAreaRate = 0.0;
                double inflowAreaRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double signedVelocity = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                                  edgeNormalVelocityMetersPerSecond[edgeIndex];
                    const double fluxAreaRate = signedVelocity * grid.edges[edgeIndex].edgeLengthMeters;
                    if (fluxAreaRate > 0.0) {
                        outflowAreaRate += fluxAreaRate;
                    } else if (fluxAreaRate < 0.0) {
                        inflowAreaRate += -fluxAreaRate;
                    }
                }
                localMaximumFluxRate =
                    std::max(localMaximumFluxRate, std::max(outflowAreaRate, inflowAreaRate) * inverseArea);
            }
            chunkMaximumSpeed[chunkIndex] = localMaximumSpeed;
            chunkMaximumFluxRate[chunkIndex] = localMaximumFluxRate;
        });

    PlateVelocitySolveOutput output{};
    output.solverIterations = totalSolverIterations;
    output.finalLinearRelativeResidual = finalLinearRelativeResidual;
    output.finalMaximumLogViscosityChange = finalMaximumLogViscosityChange;
    output.maximumTensileStressPascals = maximumTensileStressPascals;
    output.plateVelocity3dMetersPerSecond = std::move(workspace.displacementMeters);
    output.edgeNormalVelocityMetersPerSecond = std::move(edgeNormalVelocityMetersPerSecond);
    output.edgeTectonicStrainRatePerSecond = std::move(edgeStrainRatePerSecond);
    output.edgePlasticStrainRatePerSecond = std::move(edgePlasticStrainRatePerSecond);
    output.edgeYieldFraction = std::move(edgeEffectiveYieldFraction);
    output.edgeRiftOpeningFactor = std::move(edgeRiftOpeningFactor);
    output.edgeEffectiveStressPascals = std::move(edgeEffectiveStressPascals);
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        output.maximumPlateSpeedMetersPerSecond =
            std::max(output.maximumPlateSpeedMetersPerSecond, chunkMaximumSpeed[chunkIndex]);
        output.maximumCellFluxRatePerSecond =
            std::max(output.maximumCellFluxRatePerSecond, chunkMaximumFluxRate[chunkIndex]);
    }
    return output;
}

} // namespace derivean::simulation::columnTectonics
