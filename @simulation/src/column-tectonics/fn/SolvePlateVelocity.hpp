// Cohesive parallel unified visco-plastic Aitken-accelerated Picard thin-viscous-sheet plate velocity solver
// (1047 lines): solves spherical plate balance (England & McKenzie 1982; Moresi & Solomatov 1998; Tackley 2000;
// Stadler et al. 2010; Mallard et al. 2016) with exact 4 * eta_eff * H_L Cauchy triangular lattice shear matching,
// pairwise antisymmetric Molnar-Lyon-Caen resistance on crustAndLidDeltaGpe, dry-vs-wet planetary hydration yield
// stiffening, symmetric magma-ocean GPE edge weights, normal-strain-weighted trench-safe Kaus (2010) stabilization,
// smooth solid-fraction & yield-onset ramps, read-only mid-Picard live slab-pull coupling, exact NNR projection, and
// bitwise 1T == NT parity.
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
#include <array>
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

namespace detail {

// Thread-local heap capacity cache overwritten completely on every solveThinViscousSheetPlateVelocity call
// (zero cross-run physical state leakage; eliminates ~16 MB/step of temporary vector allocations on L6).
struct PlateVelocitySolverScratch {
    std::vector<double> columnPlumeGpe;
    std::vector<double> columnCrustAndLidGpe;
    std::vector<double> columnContinentalSupport;
    std::vector<double> columnGpeStiffness;
    std::vector<double> cellDragStiffness;
    std::vector<double> cellTotalDragStiffness;
    std::vector<double> cellSolidFraction;
    std::vector<double> cellBrittleThickness;
    std::vector<core::Vector3Double> baseRightHandSideNoSlab;
    columnFracture::MembraneSolverWorkspace workspace;

    std::vector<double> edgeMeanSolid;
    std::vector<double> edgeMeanLithosphere;
    std::vector<double> edgeMeanBrittle;
    std::vector<double> edgeIntactViscosity;
    std::vector<double> edgeDamagedViscosity;
    std::vector<double> edgeFaultFloorViscosity;
    std::vector<double> edgeLogDamagedViscosity;
    std::vector<double> edgeLogFaultFloorViscosity;
    std::vector<double> edgeYieldStressPascals;
    std::vector<double> edgeSeedDamage;
    std::vector<double> edgeMaximumThickenedCrustWeight;
    std::vector<double> edgeMinimumThickenedCrustWeight;
    std::vector<double> edgeMeanGpeStiffness;
    std::vector<double> edgeMinimumGpeStiffness;
    std::vector<double> edgeSubductionTrenchContrast;
    std::vector<double> edgeGeometryFactor;

    std::vector<double> edgeEffectiveViscosity;
    std::vector<double> edgeLogEffectiveViscosity;
    std::vector<double> edgeEffectiveYieldFraction;
    std::vector<double> edgeNormalStrainWeight;
    std::vector<double> edgeConvergentTrenchFactor;
    std::vector<double> edgeViscousStiffness;
    std::vector<double> edgeStrainRatePerSecond;
    std::vector<double> edgePlasticStrainRatePerSecond;
    std::vector<double> edgeNormalVelocityMetersPerSecond;
    std::vector<double> edgeRiftOpeningFactor;
    std::vector<double> edgeEffectiveStressPascals;
    std::vector<double> intactCellVorticityPerSecond;
    std::vector<core::Vector3Double> previousPicardVelocity;
    std::vector<core::Vector3Double> refreshedSlabPullForces;
    std::vector<double> refreshedSlabDragStiffness;

    std::vector<double> chunkMaximumLogViscosityChange;
    std::vector<std::uint32_t> chunkShiftedEdgeCount;
    std::vector<std::uint32_t> chunkDragChangedCellCount;
    std::vector<double> edgeLogViscosityAtLastPreconditionerBuild;
    std::vector<double> chunkVelocityDifferenceSquared;
    std::vector<double> chunkVelocityNormSquared;
    std::vector<double> chunkMaximumTensileStress;
    std::vector<double> chunkMaximumSpeed;
    std::vector<double> chunkMaximumFluxRate;

    // Per-edge safeguarded Aitken/secant relaxation history on log(eta_eff) (Aitken 1926): isolates flip-flopping
    // yield-cliff edges (damped secant w in [0.25, 0.75]) from smoothly decaying fault modes (bounded w in [0.5, 2.2]).
    std::vector<double> edgePreviousResidualLog;
    std::vector<double> edgePreviousStepLog;
};

} // namespace detail

// Solves the unified visco-plastic thin-viscous-sheet spherical plate balance (England & McKenzie 1982; Moresi &
// Solomatov 1998; Tackley 2000; Mallard et al. 2016) over warm-started Picard iterations using the matrix-free hybrid
// spherical multigrid + rigid-plate-preconditioned 2D-tangent PCG solver:
//   (eta_asth / H_asth) A_i v_i + sum_e (4 * eta_eff(eps_dot, D_e) * H_L * L_e / d_e) (v_i.t_ij + v_j.t_ji) t_ij
//       = (eta_asth / H_asth) A_i v_m,i + b_GPE,i + b_slab,i
// Strictly SPD on every Picard pass, rigid-rotation invariant on S^2, and bitwise 1T == NT deterministic.
inline void solveThinViscousSheetPlateVelocityInto(
    const planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> slabPullForcesNewtons,
    PlateVelocitySolveOutput& output, double durationSeconds = 0.0, core::WorkQueue* workQueue = nullptr,
    bool enableLiveSlabRefresh = false, std::span<const double> slabDragStiffnessNewtonsSecondsPerMeter = {}) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t adaptiveCellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t adaptiveEdgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, adaptiveCellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, adaptiveEdgeChunkSize);
    const auto strainRateGeometry = acquireStaticStrainRateGeometry(grid);
    const auto* edgeShearEntries = strainRateGeometry->edgeShearEntries.data();

    // 1. Common-depth Pratt mantle temperature reference for exact positive GPE (Turcotte & Schubert Eq. 6.382).
    const double referenceMantleTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.mantleTemperatureKelvin, 1600.0, workQueue);

    thread_local detail::PlateVelocitySolverScratch scratch{};
    auto& columnPlumeGpe = scratch.columnPlumeGpe;
    auto& columnCrustAndLidGpe = scratch.columnCrustAndLidGpe;
    auto& columnContinentalSupport = scratch.columnContinentalSupport;
    auto& columnGpeStiffness = scratch.columnGpeStiffness;
    auto& cellDragStiffness = scratch.cellDragStiffness;
    auto& cellTotalDragStiffness = scratch.cellTotalDragStiffness;
    auto& cellSolidFraction = scratch.cellSolidFraction;
    auto& cellBrittleThickness = scratch.cellBrittleThickness;
    auto& baseRightHandSideNoSlab = scratch.baseRightHandSideNoSlab;
    auto& workspace = scratch.workspace;

    columnPlumeGpe.resize(cellCount);
    columnCrustAndLidGpe.resize(cellCount);
    columnContinentalSupport.resize(cellCount);
    columnGpeStiffness.resize(cellCount);
    cellDragStiffness.resize(cellCount);
    cellTotalDragStiffness.resize(cellCount);
    cellSolidFraction.resize(cellCount);
    cellBrittleThickness.resize(cellCount);
    baseRightHandSideNoSlab.resize(cellCount);
    workspace.ensureGeometry(grid);

    std::array<std::uint8_t, planetColumns::deterministicStackChunkCapacity> stackChunkHasMotion{};
    std::vector<std::uint8_t> heapChunkHasMotion;
    std::uint8_t* chunkHasCommittedMotion = stackChunkHasMotion.data();
    if (cellChunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapChunkHasMotion.assign(cellChunkCount, 0U);
        chunkHasCommittedMotion = heapChunkHasMotion.data();
    } else {
        std::fill_n(chunkHasCommittedMotion, cellChunkCount, std::uint8_t{0U});
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localHasMotion = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double solidFraction =
                    1.0 - columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[columnIndex]);
                cellSolidFraction[columnIndex] = solidFraction;
                cellBrittleThickness[columnIndex] = columnFracture::computeBrittleLithosphereThicknessMeters(
                    columns.lithosphereThicknessMeters[columnIndex], columns.surfaceTemperatureKelvin[columnIndex],
                    columns.mantleTemperatureKelvin[columnIndex], columns.surfaceLiquidFraction[columnIndex]);
                const auto gpeComponents = planetColumns::computeColumnLithosphericGpeComponents(
                    columns, columnIndex, referenceMantleTemperature);
                columnPlumeGpe[columnIndex] = gpeComponents.plumeGpeNewtonsPerMeter;
                columnCrustAndLidGpe[columnIndex] = gpeComponents.crustAndLidGpeNewtonsPerMeter;
                columnContinentalSupport[columnIndex] = gpeComponents.continentalSupportForceNewtonsPerMeter;
                columnGpeStiffness[columnIndex] =
                    planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(columns, columnIndex, true);

                const double asthenosphereViscosity = columnMantle::computeAsthenosphereViscosityPascalSeconds(
                    columns.mantleTemperatureKelvin[columnIndex]);
                cellDragStiffness[columnIndex] =
                    (asthenosphereViscosity / columnMantle::asthenosphereChannelThicknessMeters) *
                    grid.cellAreasSquareMeters[columnIndex];

                const double velocityEast = columns.plateVelocityEastMetersPerSecond[columnIndex];
                const double velocityNorth = columns.plateVelocityNorthMetersPerSecond[columnIndex];
                if (velocityEast != 0.0 || velocityNorth != 0.0) {
                    localHasMotion = 1U;
                }
                const auto& east = grid.cellEastTangents[columnIndex];
                const auto& north = grid.cellNorthTangents[columnIndex];
                workspace.displacementMeters[columnIndex] =
                    core::addVectors(core::scaleVector(east, velocityEast), core::scaleVector(north, velocityNorth));
            }
            chunkHasCommittedMotion[chunkIndex] = localHasMotion;
        });

    bool hasCommittedPlateVelocity = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        if (chunkHasCommittedMotion[chunkIndex] != 0U) {
            hasCommittedPlateVelocity = true;
            break;
        }
    }

    // Assemble basal mantle drag + solid-weighted GPE gradient once (constant across Picard iterations).
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto& east = grid.cellEastTangents[cellIndex];
                const auto& north = grid.cellNorthTangents[cellIndex];
                const core::Vector3Double mantleVelocity =
                    core::addVectors(core::scaleVector(east, columns.mantleVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(north, columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
                core::Vector3Double force = core::scaleVector(mantleVelocity, cellDragStiffness[cellIndex]);

                // Symmetric edge-mean solid fraction and exact pairwise antisymmetric Molnar & Lyon-Caen (1988)
                // continental margin resistance guarantee exact local action-reaction across every edge, zero phantom
                // +grad(F_support) forces (|effectiveCrustAndLidDeltaGpe| <= |crustAndLidDeltaGpe|), zero reversed
                // ridge-into-continent push, and 100% un-damped oceanic ridge & mantle plume GPE driving forces.
                const double selfSolid = cellSolidFraction[cellIndex];
                const double selfPlumeGpe = columnPlumeGpe[cellIndex];
                const double selfCrustAndLidGpe = columnCrustAndLidGpe[cellIndex];
                const double selfContinentalSupport = columnContinentalSupport[cellIndex];
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const auto& edge = grid.edges[edgeIndex];
                    const bool isFirst = (edge.firstCellIndex == cellIndex);
                    const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                    const double edgeSolidWeight = 0.5 * (selfSolid + cellSolidFraction[neighborIndex]);
                    if (!(edgeSolidWeight > 1.0e-4)) {
                        continue;
                    }
                    const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                    const double plumeDeltaGpe = selfPlumeGpe - columnPlumeGpe[neighborIndex];
                    const double crustAndLidDeltaGpe = selfCrustAndLidGpe - columnCrustAndLidGpe[neighborIndex];
                    double effectiveCrustAndLidDeltaGpe = crustAndLidDeltaGpe;
                    if (crustAndLidDeltaGpe != 0.0) {
                        const double higherContinentalSupport = crustAndLidDeltaGpe > 0.0
                                                                    ? selfContinentalSupport
                                                                    : columnContinentalSupport[neighborIndex];
                        if (higherContinentalSupport > 0.0) {
                            const double absoluteDelta = std::abs(crustAndLidDeltaGpe);
                            const double excessMagnitude = planetColumns::smoothExcessAboveThreshold(
                                absoluteDelta, higherContinentalSupport, 0.10 * higherContinentalSupport);
                            const double boundedExcess = std::min(excessMagnitude, absoluteDelta);
                            effectiveCrustAndLidDeltaGpe = crustAndLidDeltaGpe > 0.0 ? boundedExcess : -boundedExcess;
                        }
                    }
                    const double gpePushNewtons =
                        0.5 * edgeSolidWeight * (plumeDeltaGpe + effectiveCrustAndLidDeltaGpe) * edge.edgeLengthMeters;
                    force = core::addVectors(force, core::scaleVector(tangent, gpePushNewtons));
                }
                baseRightHandSideNoSlab[cellIndex] = force;
            }
        });

    auto& chunkDragChangedCellCount = scratch.chunkDragChangedCellCount;
    chunkDragChangedCellCount.resize(cellChunkCount);

    const auto assembleRightHandSideWithSlabPull = [&](std::span<const core::Vector3Double> activeSlabPullForces,
                                                       std::span<const double> activeSlabDragStiffness,
                                                       bool detectSignificantDragChange = false) -> bool {
        planetColumns::dispatchDeterministicChunks(
            cellCount, adaptiveCellChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                std::uint32_t localDragChangedCount = 0U;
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
                    const double nextTotalDrag = cellDragStiffness[cellIndex] + slabDrag;
                    if (detectSignificantDragChange) {
                        const double previousTotalDrag = cellTotalDragStiffness[cellIndex];
                        if (nextTotalDrag > 2.0 * previousTotalDrag || previousTotalDrag > 2.0 * nextTotalDrag) {
                            ++localDragChangedCount;
                        }
                    }
                    cellTotalDragStiffness[cellIndex] = nextTotalDrag;
                    const auto& normal = grid.cellDirections[cellIndex];
                    workspace.rightHandSideNewtons[cellIndex] =
                        core::subtractVectors(force, core::scaleVector(normal, core::computeDotProduct(force, normal)));
                }
                if (detectSignificantDragChange) {
                    chunkDragChangedCellCount[chunkIndex] = localDragChangedCount;
                }
            });
        // Balance net global driving torque before PCG so asymmetric one-sided slab pull cannot spin S^2.
        removeNetRigidRotationOnSphere(grid, cellTotalDragStiffness, workspace.rightHandSideNewtons, true, workQueue);
        if (!detectSignificantDragChange) {
            return false;
        }
        std::size_t totalDragChangedCells = 0U;
        for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
            totalDragChangedCells += chunkDragChangedCellCount[chunkIndex];
        }
        return totalDragChangedCells * 400U > static_cast<std::size_t>(cellCount);
    };
    (void)assembleRightHandSideWithSlabPull(slabPullForcesNewtons, slabDragStiffnessNewtonsSecondsPerMeter, false);

    // 2. Precompute per-edge static visco-plastic rheology properties (intact viscosity, Reuss shear-zone floor,
    //    damaged yield stress including Lenardic craton stiffening and dry-vs-wet hydration stiffening, and L-stable
    //    Kaus, Muhlhaus & May 2010 theta = 1.0 implicit GPE stabilization weights).
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double stabilizationDurationSeconds =
        std::min(std::max(0.0, durationSeconds), maximumKausStabilizationDurationSeconds);

    double planetWaterInventoryHydration = 1.0;
    if (columns.parameters.enableAtmosphere) {
        const double silicateMassKilograms =
            std::max(1.0, columns.parameters.totalMassKilograms * (1.0 - columns.parameters.ironMassFraction));
        const double accessibleWaterMassKilograms = columns.atmosphere.condensedSurfaceWaterMassKilograms +
                                                    columns.atmosphere.atmosphericWaterVaporMassKilograms +
                                                    0.25 * columns.atmosphere.mantleWaterMassKilograms;
        const double accessibleWaterFraction = accessibleWaterMassKilograms / silicateMassKilograms;
        planetWaterInventoryHydration =
            accessibleWaterFraction / (accessibleWaterFraction + hydrationHalfSaturationWaterMassFraction);
    }

    auto& edgeMeanSolid = scratch.edgeMeanSolid;
    auto& edgeMeanLithosphere = scratch.edgeMeanLithosphere;
    auto& edgeMeanBrittle = scratch.edgeMeanBrittle;
    auto& edgeIntactViscosity = scratch.edgeIntactViscosity;
    auto& edgeDamagedViscosity = scratch.edgeDamagedViscosity;
    auto& edgeFaultFloorViscosity = scratch.edgeFaultFloorViscosity;
    auto& edgeLogDamagedViscosity = scratch.edgeLogDamagedViscosity;
    auto& edgeLogFaultFloorViscosity = scratch.edgeLogFaultFloorViscosity;
    auto& edgeYieldStressPascals = scratch.edgeYieldStressPascals;
    auto& edgeSeedDamage = scratch.edgeSeedDamage;
    auto& edgeMaximumThickenedCrustWeight = scratch.edgeMaximumThickenedCrustWeight;
    auto& edgeMinimumThickenedCrustWeight = scratch.edgeMinimumThickenedCrustWeight;
    auto& edgeMeanGpeStiffness = scratch.edgeMeanGpeStiffness;
    auto& edgeMinimumGpeStiffness = scratch.edgeMinimumGpeStiffness;
    auto& edgeSubductionTrenchContrast = scratch.edgeSubductionTrenchContrast;
    auto& edgeGeometryFactor = scratch.edgeGeometryFactor;

    edgeMeanSolid.resize(edgeCount);
    edgeMeanLithosphere.resize(edgeCount);
    edgeMeanBrittle.resize(edgeCount);
    edgeIntactViscosity.resize(edgeCount);
    edgeDamagedViscosity.resize(edgeCount);
    edgeFaultFloorViscosity.resize(edgeCount);
    edgeLogDamagedViscosity.resize(edgeCount);
    edgeLogFaultFloorViscosity.resize(edgeCount);
    edgeYieldStressPascals.resize(edgeCount);
    edgeSeedDamage.resize(edgeCount);
    edgeMaximumThickenedCrustWeight.resize(edgeCount);
    edgeMinimumThickenedCrustWeight.resize(edgeCount);
    edgeMeanGpeStiffness.resize(edgeCount);
    edgeMinimumGpeStiffness.resize(edgeCount);
    edgeSubductionTrenchContrast.resize(edgeCount);
    edgeGeometryFactor.resize(edgeCount);

    planetColumns::dispatchDeterministicChunks(
        edgeCount, adaptiveEdgeChunkSize, workQueue,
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

                // Dry-vs-wet planetary hydrothermal fault-zone stiffening (Tackley 2000; Kohlstedt, Evans & Mackwell
                // 1995; Sandwell & Schubert 1992): desiccated or supercritical (> 647 K, e.g. Venus) planets lack
                // pore-fluid weakening on oceanic faults, raising effective yield by up to 3.5x into a stagnant lid
                // while wet Earth (or enableAtmosphere == false controls) retains active mobile-lid plate tectonics.
                double dryYieldStiffeningMultiplier = 1.0;
                if (columns.parameters.enableAtmosphere) {
                    const double edgeMeanSurfaceTemperature =
                        0.5 * (columns.surfaceTemperatureKelvin[first] + columns.surfaceTemperatureKelvin[second]);
                    const double thermalDryRatio =
                        std::clamp((edgeMeanSurfaceTemperature - 500.0) / (647.096 - 500.0), 0.0, 1.0);
                    const double surfaceThermalHydration =
                        1.0 - thermalDryRatio * thermalDryRatio * (3.0 - 2.0 * thermalDryRatio);
                    const double effectiveHydration = planetWaterInventoryHydration * surfaceThermalHydration;
                    dryYieldStiffeningMultiplier =
                        1.0 + dryLithosphereYieldStiffeningFactor * (1.0 - effectiveHydration);
                }

                // Pressure-limited Byerlee/Tackley yield stress modulated by advected multi-octave fractal
                // lithospheric fabric (Turcotte 1989; Scholz 2002), dry-vs-wet hydrothermal stiffening, Lenardic (2003)
                // intact-craton strengthening, and Lavier (2000) plastic strain-weakening damage degradation (intact
                // continental passive-margin support is enforced pairwise antisymmetrically on crustAndLidDeltaGpe
                // above).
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
                    fractalStrengthFactor * dryYieldStiffeningMultiplier;
                const double interiorKeel =
                    std::min(columns.cratonicKeelThicknessMeters[first], columns.cratonicKeelThicknessMeters[second]);
                const double keelFraction = interiorKeel / (interiorKeel + cratonicSutureKeelScaleMeters);
                const double cratonYieldMultiplier =
                    1.0 + cratonicYieldStiffeningFactor * (keelFraction * keelFraction) * intactFraction;

                const double yieldStressPascals =
                    (baseYieldPascals * cratonYieldMultiplier) * (1.0 - damageYieldWeakeningFraction * seedDamage);

                // Precompute mean and minimum Kaus (2010) crustal GPE stiffnesses and subduction-trench contrast:
                // outward-spreading thickened arcs/orogens receive mean stiffness stabilization while actively
                // converging continent-ocean subduction trenches drop to min stiffness/excess so continental stiffness
                // never leaks onto adjacent oceanic subduction zones.
                const double excessFirst =
                    std::max(0.0, columns.basaltThicknessMeters[first] - equilibriumRidgeBasaltThicknessMeters) +
                    columns.felsicThicknessMeters[first];
                const double excessSecond =
                    std::max(0.0, columns.basaltThicknessMeters[second] - equilibriumRidgeBasaltThicknessMeters) +
                    columns.felsicThicknessMeters[second];
                const double maximumExcessCrustMeters = std::max(excessFirst, excessSecond);
                const double minimumExcessCrustMeters = std::min(excessFirst, excessSecond);
                const double firstSlabLoad = columns.slabPullLoadKilogramsPerSquareMeter[first];
                const double secondSlabLoad = columns.slabPullLoadKilogramsPerSquareMeter[second];
                const double firstSlabWeight = firstSlabLoad > 0.0 ? (firstSlabLoad / (firstSlabLoad + 5.0e5)) : 0.0;
                const double secondSlabWeight =
                    secondSlabLoad > 0.0 ? (secondSlabLoad / (secondSlabLoad + 5.0e5)) : 0.0;
                const double firstExcessWeight =
                    excessFirst / (excessFirst + gpeStabilizationExcessCrustHalfScaleMeters);
                const double secondExcessWeight =
                    excessSecond / (excessSecond + gpeStabilizationExcessCrustHalfScaleMeters);

                edgeMeanSolid[edgeIndex] = meanSolid;
                edgeMeanLithosphere[edgeIndex] = meanLithosphere;
                edgeMeanBrittle[edgeIndex] = meanBrittle;
                edgeIntactViscosity[edgeIndex] = intactViscosity;
                edgeDamagedViscosity[edgeIndex] = damagedViscosity;
                edgeFaultFloorViscosity[edgeIndex] = faultFloorViscosity;
                edgeLogDamagedViscosity[edgeIndex] = std::log(std::max(damagedViscosity, 1.0));
                edgeLogFaultFloorViscosity[edgeIndex] = std::log(std::max(faultFloorViscosity, 1.0));
                edgeYieldStressPascals[edgeIndex] = yieldStressPascals;
                edgeSeedDamage[edgeIndex] = seedDamage;
                edgeMaximumThickenedCrustWeight[edgeIndex] =
                    maximumExcessCrustMeters / (maximumExcessCrustMeters + gpeStabilizationExcessCrustHalfScaleMeters);
                edgeMinimumThickenedCrustWeight[edgeIndex] =
                    minimumExcessCrustMeters / (minimumExcessCrustMeters + gpeStabilizationExcessCrustHalfScaleMeters);
                edgeMeanGpeStiffness[edgeIndex] = 0.5 * (columnGpeStiffness[first] + columnGpeStiffness[second]);
                edgeMinimumGpeStiffness[edgeIndex] = std::min(columnGpeStiffness[first], columnGpeStiffness[second]);
                edgeSubductionTrenchContrast[edgeIndex] =
                    std::max(firstSlabWeight * secondExcessWeight, secondSlabWeight * firstExcessWeight);
                edgeGeometryFactor[edgeIndex] = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            }
        });

    // 3. Committed-state-warm-started visco-plastic Picard loop (Tackley 2000; Moresi & Solomatov 1998; Stadler 2010).
    auto& edgeEffectiveViscosity = scratch.edgeEffectiveViscosity;
    auto& edgeLogEffectiveViscosity = scratch.edgeLogEffectiveViscosity;
    auto& edgeEffectiveYieldFraction = scratch.edgeEffectiveYieldFraction;
    auto& edgeNormalStrainWeight = scratch.edgeNormalStrainWeight;
    auto& edgeConvergentTrenchFactor = scratch.edgeConvergentTrenchFactor;
    auto& edgeViscousStiffness = scratch.edgeViscousStiffness;
    auto& edgeStrainRatePerSecond = scratch.edgeStrainRatePerSecond;
    auto& edgePlasticStrainRatePerSecond = scratch.edgePlasticStrainRatePerSecond;
    auto& edgeNormalVelocityMetersPerSecond = scratch.edgeNormalVelocityMetersPerSecond;
    auto& edgeRiftOpeningFactor = scratch.edgeRiftOpeningFactor;
    auto& edgeEffectiveStressPascals = scratch.edgeEffectiveStressPascals;
    auto& intactCellVorticityPerSecond = scratch.intactCellVorticityPerSecond;
    auto& chunkMaximumLogViscosityChange = scratch.chunkMaximumLogViscosityChange;
    auto& chunkShiftedEdgeCount = scratch.chunkShiftedEdgeCount;
    auto& edgeLogViscosityAtLastPreconditionerBuild = scratch.edgeLogViscosityAtLastPreconditionerBuild;
    auto& refreshedSlabPullForces = scratch.refreshedSlabPullForces;
    auto& refreshedSlabDragStiffness = scratch.refreshedSlabDragStiffness;
    auto& previousPicardVelocity = scratch.previousPicardVelocity;
    auto& chunkVelocityDifferenceSquared = scratch.chunkVelocityDifferenceSquared;
    auto& chunkVelocityNormSquared = scratch.chunkVelocityNormSquared;
    auto& chunkMaximumTensileStress = scratch.chunkMaximumTensileStress;
    auto& edgePreviousResidualLog = scratch.edgePreviousResidualLog;
    auto& edgePreviousStepLog = scratch.edgePreviousStepLog;

    edgeEffectiveViscosity.resize(edgeCount);
    edgeLogEffectiveViscosity.resize(edgeCount);
    edgeEffectiveYieldFraction.resize(edgeCount);
    edgeNormalStrainWeight.resize(edgeCount);
    edgeConvergentTrenchFactor.resize(edgeCount);
    edgeViscousStiffness.resize(edgeCount);
    edgeStrainRatePerSecond.resize(edgeCount);
    edgePlasticStrainRatePerSecond.resize(edgeCount);
    edgeNormalVelocityMetersPerSecond.resize(edgeCount);
    edgeRiftOpeningFactor.resize(edgeCount);
    edgeEffectiveStressPascals.resize(edgeCount);
    chunkMaximumLogViscosityChange.resize(edgeChunkCount);
    chunkShiftedEdgeCount.resize(edgeChunkCount);
    edgeLogViscosityAtLastPreconditionerBuild.resize(edgeCount);
    chunkVelocityDifferenceSquared.resize(cellChunkCount);
    chunkVelocityNormSquared.resize(cellChunkCount);
    chunkMaximumTensileStress.resize(edgeChunkCount);
    edgePreviousResidualLog.assign(edgeCount, 0.0);
    edgePreviousStepLog.assign(edgeCount, 0.0);

    constexpr double activeCollisionVelocityScale = 0.005 / chronology::secondsPerJulianYear;
    const auto computeSolidYieldGate = [](double meanSolid) noexcept -> double {
        const double ramp = std::clamp((meanSolid - 0.15) / 0.20, 0.0, 1.0);
        return ramp * ramp * (3.0 - 2.0 * ramp);
    };

    // L-stable backward-Euler Kaus, Muhlhaus & May (2010) theta = 1.0 free-surface GPE stabilization weighted by the
    // normal-strain fraction (zero artificial dt-dependent shear viscosity on pure strike-slip transform faults),
    // trench-gated so continental stiffness never leaks onto converging oceanic subduction trenches, and capped at
    // <= 2 * eta_intact * H_L.
    const auto computeEdgeGpeStabilizationViscosityMeters = [&](std::size_t edgeIndex) noexcept {
        const double meanSolid = edgeMeanSolid[edgeIndex];
        const double intactFraction = std::clamp(1.0 - edgeEffectiveYieldFraction[edgeIndex], 0.0, 1.0);
        const double trenchFactor = edgeConvergentTrenchFactor[edgeIndex];
        const double effectiveThickenedWeight =
            edgeMaximumThickenedCrustWeight[edgeIndex] +
            trenchFactor * (edgeMinimumThickenedCrustWeight[edgeIndex] - edgeMaximumThickenedCrustWeight[edgeIndex]);
        const double effectiveGpeStiffness =
            edgeMeanGpeStiffness[edgeIndex] +
            trenchFactor * (edgeMinimumGpeStiffness[edgeIndex] - edgeMeanGpeStiffness[edgeIndex]);
        const double stabilizationGate = std::max(intactFraction * intactFraction, effectiveThickenedWeight);
        const double rawStabilizationViscosityMeters = stabilizationDurationSeconds * meanSolid * stabilizationGate *
                                                       edgeNormalStrainWeight[edgeIndex] * effectiveGpeStiffness;
        const double maximumStabilizationViscosityMeters =
            2.0 * edgeIntactViscosity[edgeIndex] * meanSolid * edgeMeanLithosphere[edgeIndex];
        return std::min(rawStabilizationViscosityMeters, maximumStabilizationViscosityMeters);
    };

    // Exact 2*(1+nu)/(1-nu) = 4.0 sheet factor for nu = 1/3 Cauchy triangular central-force lattice matching
    // incompressible 2D thin-viscous-sheet shear 2*eta*H_L (England & McKenzie 1982; Ostoja-Starzewski 2002).
    const auto computeEdgeViscousStiffness = [&](std::size_t edgeIndex) noexcept {
        const double meanSolid = edgeMeanSolid[edgeIndex];
        const double gpeStabilizationViscosityMeters = computeEdgeGpeStabilizationViscosityMeters(edgeIndex);
        return (4.0 * edgeEffectiveViscosity[edgeIndex] * meanSolid * edgeMeanLithosphere[edgeIndex] +
                gpeStabilizationViscosityMeters) *
               edgeGeometryFactor[edgeIndex];
    };

    previousPicardVelocity.assign(cellCount, core::Vector3Double{});
    if (hasCommittedPlateVelocity) {
        // Seed pass-0 effective viscosity directly on the committed step's yield surface so the warm-started
        // displacementMeters initial guess stays consistent with active yielded plate boundaries instead of spiking
        // residuals 100x on pass 0.
        computeIntactWeightedCellVorticityPerSecond(grid, workspace.displacementMeters, edgeSeedDamage,
                                                    intactCellVorticityPerSecond, workQueue, strainRateGeometry.get());
        const auto* velocityData = workspace.displacementMeters.data();
        const double* vorticityData = intactCellVorticityPerSecond.data();
        planetColumns::dispatchDeterministicChunks(
            edgeCount, adaptiveEdgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = grid.edges[edgeIndex];
                    const std::uint32_t firstCell = edge.firstCellIndex;
                    const std::uint32_t secondCell = edge.secondCellIndex;
                    const double velocityFromFirst =
                        core::computeDotProduct(velocityData[firstCell], edge.outwardTangentFromFirst);
                    const double velocityFromSecond =
                        core::computeDotProduct(velocityData[secondCell], edge.outwardTangentFromSecond);
                    const double edgeConvergence = velocityFromFirst + velocityFromSecond;
                    const double normalStrainRate =
                        std::abs(edgeConvergence) / std::max(edge.centerDistanceMeters, 1.0);
                    const double strainRate =
                        computeKillingInvariantEdgeStrainRateFast(edgeShearEntries[edgeIndex], firstCell, secondCell,
                                                                  velocityData, vorticityData, normalStrainRate);
                    const double normalStrainFraction =
                        (strainRate > 1.0e-30) ? std::clamp(normalStrainRate / strainRate, 0.0, 1.0) : 1.0;
                    edgeNormalStrainWeight[edgeIndex] = normalStrainFraction * normalStrainFraction;
                    const double positiveConvergence = std::max(0.0, edgeConvergence);
                    edgeConvergentTrenchFactor[edgeIndex] =
                        edgeSubductionTrenchContrast[edgeIndex] *
                        (positiveConvergence / (positiveConvergence + activeCollisionVelocityScale));

                    const double intactViscosity = edgeIntactViscosity[edgeIndex];
                    const double damagedViscosity = edgeDamagedViscosity[edgeIndex];
                    const double faultFloorViscosity = edgeFaultFloorViscosity[edgeIndex];
                    const double meanSolid = edgeMeanSolid[edgeIndex];
                    const double solidYieldGate = computeSolidYieldGate(meanSolid);
                    double seededViscosity = damagedViscosity;
                    double seededLogViscosity = edgeLogDamagedViscosity[edgeIndex];
                    if (solidYieldGate > 0.0 && edgeMeanBrittle[edgeIndex] > 1.0 && strainRate > 1.0e-22) {
                        const double yieldStressPascals = edgeYieldStressPascals[edgeIndex];
                        const double trialStressPascals = 2.0 * damagedViscosity * meanSolid * strainRate;
                        if (trialStressPascals > yieldStressPascals) {
                            const double yieldedViscosity =
                                std::clamp(yieldStressPascals / (2.0 * meanSolid * strainRate), faultFloorViscosity,
                                           damagedViscosity);
                            const double yieldedLogViscosity = (yieldedViscosity == faultFloorViscosity)
                                                                   ? edgeLogFaultFloorViscosity[edgeIndex]
                                                                   : std::log(std::max(yieldedViscosity, 1.0));
                            seededLogViscosity =
                                edgeLogDamagedViscosity[edgeIndex] +
                                solidYieldGate * (yieldedLogViscosity - edgeLogDamagedViscosity[edgeIndex]);
                            seededViscosity =
                                (solidYieldGate >= 1.0)
                                    ? yieldedViscosity
                                    : std::clamp(std::exp(seededLogViscosity), faultFloorViscosity, damagedViscosity);
                        }
                    }
                    edgeEffectiveViscosity[edgeIndex] = seededViscosity;
                    edgeLogEffectiveViscosity[edgeIndex] = seededLogViscosity;
                    const double yieldedRatio = 1.0 - seededViscosity / std::max(intactViscosity, 1.0);
                    edgeEffectiveYieldFraction[edgeIndex] = std::clamp(
                        std::max(edgeSeedDamage[edgeIndex], yieldedRatio), 0.0, columnFracture::maximumDamageValue);
                    edgeViscousStiffness[edgeIndex] = computeEdgeViscousStiffness(edgeIndex);
                }
            });
    } else {
        planetColumns::dispatchDeterministicChunks(
            edgeCount, adaptiveEdgeChunkSize, workQueue,
            [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    edgeEffectiveViscosity[edgeIndex] = edgeDamagedViscosity[edgeIndex];
                    edgeLogEffectiveViscosity[edgeIndex] = edgeLogDamagedViscosity[edgeIndex];
                    edgeEffectiveYieldFraction[edgeIndex] = edgeSeedDamage[edgeIndex];
                    edgeNormalStrainWeight[edgeIndex] = 1.0;
                    edgeConvergentTrenchFactor[edgeIndex] = 0.0;
                    edgeViscousStiffness[edgeIndex] = computeEdgeViscousStiffness(edgeIndex);
                }
            });
    }

    const std::uint32_t effectiveMaximumIterations =
        std::max(maximumPlateVelocitySolverIterations,
                 static_cast<std::uint32_t>(std::ceil(2.0 * std::sqrt(static_cast<double>(cellCount)))));
    // Eisenstat & Walker (1996, SIAM J. Sci. Comput. 17:16-32) inexact linear forcing tolerance: avoids oversolving
    // early Picard linear systems while viscosity is changing rapidly, tightening smoothly to 3e-3 before the final
    // strict 2e-4 linear solve.
    constexpr double minimumIntermediatePicardTolerance = 3.0e-3;
    constexpr double maximumIntermediatePicardTolerance = 5.0e-2;
    constexpr double preSlabRefreshRelaxationWeight = 0.75;
    constexpr double minimumSignFlipSecantWeight = 0.25;
    constexpr double maximumSignFlipSecantWeight = 0.75;
    constexpr double minimumMonotoneAitkenWeight = 0.50;
    constexpr double maximumMonotoneAitkenWeight = 2.20;
    const std::uint32_t aitkenStartIteration = enableLiveSlabRefresh ? 3U : 2U;

    std::uint32_t totalSolverIterations = 0U;
    std::uint32_t lastLinearSolverIterations = 0U;
    std::uint32_t consecutiveConvergedVelocityPasses = 0U;
    std::size_t shiftedEdgesSinceRebuild = 0U;
    double finalLinearRelativeResidual = 0.0;
    double finalMaximumLogViscosityChange = 0.0;
    bool slabRefreshModifiedDrag = false;
    double lastRelativeVelocityChange = 1.0;
    double maximumTensileStressPascals = 0.0;
    const std::uint32_t iterationCount = std::max(1U, viscoPlasticPicardIterationCount);

    for (std::uint32_t picardIteration = 0U; picardIteration < iterationCount; ++picardIteration) {
        const bool isFinalPicardPass = (picardIteration + 1U == iterationCount);
        const bool useAitkenSecantOnThisPass = !isFinalPicardPass && (picardIteration >= aitkenStartIteration);
        const double solveTolerance =
            isFinalPicardPass ? plateVelocitySolverRelativeTolerance
                              : std::clamp(0.25 * lastRelativeVelocityChange, minimumIntermediatePicardTolerance,
                                           maximumIntermediatePicardTolerance);

        // Rebuild the SPD multigrid hierarchy & rigid-plate coarse space on pass 0, when a mid-Picard slab-drag refresh
        // shifts > 0.25% of cells by > 2x, when > 2% of edges shifted > 0.75 log-units since the last build, or
        // reactively if PCG took >= 8 iterations. Skip pass-1 rebuild when a mid-Picard slab refresh follows. Because
        // multigrid is strictly a Krylov preconditioner, exact linear residual convergence is unaffected while
        // eliminating redundant ~4 ms hierarchy rebuilds on settled Picard iterations.
        const bool allowIntermediateRebuild = !enableLiveSlabRefresh || (picardIteration != 1U);
        const bool shouldRebuildPreconditioner =
            (picardIteration == 0U) || (picardIteration == 2U && slabRefreshModifiedDrag) ||
            (allowIntermediateRebuild &&
             ((shiftedEdgesSinceRebuild * 50U > edgeCount) || (lastLinearSolverIterations >= 8U)));
        if (shouldRebuildPreconditioner) {
            std::copy(edgeLogEffectiveViscosity.begin(), edgeLogEffectiveViscosity.end(),
                      edgeLogViscosityAtLastPreconditionerBuild.begin());
        }
        const auto report = columnFracture::solveMatrixFreeMembraneEquilibrium(
            grid, cellTotalDragStiffness, edgeViscousStiffness, workspace, effectiveMaximumIterations, solveTolerance,
            workQueue, edgeEffectiveYieldFraction, true, shouldRebuildPreconditioner);
        totalSolverIterations += report.iterations;
        lastLinearSolverIterations = report.iterations;
        finalLinearRelativeResidual = report.relativeResidual;

        // Guard CFL overflow and project into exact area-weighted NNR frame before evaluating Killing-invariant strain.
        planetColumns::dispatchDeterministicChunks(
            cellCount, adaptiveCellChunkSize, workQueue,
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

        double relativeVelocityChange = 0.0;
        if (!isFinalPicardPass) {
            planetColumns::dispatchDeterministicChunks(
                cellCount, adaptiveCellChunkSize, workQueue,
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
            relativeVelocityChange = totalVelocityNormSquared > 0.0
                                         ? std::sqrt(totalVelocityDifferenceSquared / totalVelocityNormSquared)
                                         : 0.0;
            lastRelativeVelocityChange = relativeVelocityChange;
        }

        computeIntactWeightedCellVorticityPerSecond(grid, workspace.displacementMeters, edgeEffectiveYieldFraction,
                                                    intactCellVorticityPerSecond, workQueue, strainRateGeometry.get());

        const auto* velocityData = workspace.displacementMeters.data();
        const double* vorticityData = intactCellVorticityPerSecond.data();
        const double baseRelaxationWeight =
            (enableLiveSlabRefresh && picardIteration < 2U) ? preSlabRefreshRelaxationWeight : 1.0;
        planetColumns::dispatchDeterministicChunks(
            edgeCount, adaptiveEdgeChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                double localMaximumLogChange = 0.0;
                double localMaximumTensileStress = 0.0;
                std::uint32_t localShiftedEdgeCount = 0U;
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& edge = grid.edges[edgeIndex];
                    const std::uint32_t firstCell = edge.firstCellIndex;
                    const std::uint32_t secondCell = edge.secondCellIndex;
                    const double velocityFromFirst =
                        core::computeDotProduct(velocityData[firstCell], edge.outwardTangentFromFirst);
                    const double velocityFromSecond =
                        core::computeDotProduct(velocityData[secondCell], edge.outwardTangentFromSecond);
                    const double normalVelocity = 0.5 * (velocityFromFirst - velocityFromSecond);
                    edgeNormalVelocityMetersPerSecond[edgeIndex] = normalVelocity;

                    const double edgeConvergence = velocityFromFirst + velocityFromSecond;
                    const double normalStrainRate =
                        std::abs(edgeConvergence) / std::max(edge.centerDistanceMeters, 1.0);
                    const double strainRate =
                        computeKillingInvariantEdgeStrainRateFast(edgeShearEntries[edgeIndex], firstCell, secondCell,
                                                                  velocityData, vorticityData, normalStrainRate);
                    edgeStrainRatePerSecond[edgeIndex] = strainRate;

                    const double intactViscosity = edgeIntactViscosity[edgeIndex];
                    const double damagedViscosity = edgeDamagedViscosity[edgeIndex];
                    const double faultFloorViscosity = edgeFaultFloorViscosity[edgeIndex];
                    const double yieldStressPascals = edgeYieldStressPascals[edgeIndex];
                    const double meanSolid = edgeMeanSolid[edgeIndex];
                    const double solidYieldGate = computeSolidYieldGate(meanSolid);
                    const double currentViscosity = edgeEffectiveViscosity[edgeIndex];
                    const double currentStabilizationViscosityMeters =
                        computeEdgeGpeStabilizationViscosityMeters(edgeIndex);
                    const double stabilizedSheetViscosity =
                        currentViscosity + ((meanSolid > 1.0e-4 && edgeMeanLithosphere[edgeIndex] > 1.0)
                                                ? (currentStabilizationViscosityMeters /
                                                   (4.0 * meanSolid * edgeMeanLithosphere[edgeIndex]))
                                                : 0.0);
                    const double actualStressPascals = 2.0 * currentViscosity * meanSolid * strainRate;
                    const double stabilizedStressPascals = 2.0 * stabilizedSheetViscosity * meanSolid * strainRate;
                    double targetLogViscosity = edgeLogDamagedViscosity[edgeIndex];
                    double plasticStrainRate = 0.0;

                    if (solidYieldGate > 0.0 && edgeMeanBrittle[edgeIndex] > 1.0 && strainRate > 1.0e-22) {
                        const double damagedTrialStressPascals = 2.0 * damagedViscosity * meanSolid * strainRate;
                        if (damagedTrialStressPascals > yieldStressPascals) {
                            const double yieldedViscosity =
                                std::clamp(yieldStressPascals / (2.0 * meanSolid * strainRate), faultFloorViscosity,
                                           damagedViscosity);
                            const double yieldedLogViscosity = (yieldedViscosity == faultFloorViscosity)
                                                                   ? edgeLogFaultFloorViscosity[edgeIndex]
                                                                   : std::log(std::max(yieldedViscosity, 1.0));
                            targetLogViscosity =
                                edgeLogDamagedViscosity[edgeIndex] +
                                solidYieldGate * (yieldedLogViscosity - edgeLogDamagedViscosity[edgeIndex]);
                            // Smooth plastic strain-rate onset over [0.85, 1.0] * yieldStress using stabilized sheet
                            // stress so Kaus stabilization never starves active yielding collision faults.
                            const double onsetRamp = std::clamp((stabilizedStressPascals - 0.85 * yieldStressPascals) /
                                                                    std::max(0.15 * yieldStressPascals, 1.0),
                                                                0.0, 1.0);
                            const double plasticOnsetWeight = onsetRamp * onsetRamp * (3.0 - 2.0 * onsetRamp);
                            if (plasticOnsetWeight > 0.0) {
                                plasticStrainRate =
                                    solidYieldGate * plasticOnsetWeight * strainRate *
                                    std::max(0.0, 1.0 - currentViscosity / std::max(intactViscosity, 1.0));
                            }
                        }
                    }

                    const double currentLogViscosity = edgeLogEffectiveViscosity[edgeIndex];
                    const double residualLog = targetLogViscosity - currentLogViscosity;
                    if (residualLog != 0.0) {
                        localMaximumLogChange = std::max(localMaximumLogChange, std::abs(residualLog));
                    }

                    if (!isFinalPicardPass) {
                        double relaxationWeight = baseRelaxationWeight;
                        if (useAitkenSecantOnThisPass) {
                            const double previousStep = edgePreviousStepLog[edgeIndex];
                            if (std::abs(previousStep) > 1.0e-9) {
                                const double previousResidual = edgePreviousResidualLog[edgeIndex];
                                const double deltaResidual = residualLog - previousResidual;
                                if (residualLog * previousResidual < 0.0) {
                                    // Sign-flipping yield-cliff edge: exact local secant damping eliminates 2-cycle.
                                    relaxationWeight =
                                        std::clamp(std::abs(previousStep) / (std::abs(deltaResidual) + 1.0e-12),
                                                   minimumSignFlipSecantWeight, maximumSignFlipSecantWeight);
                                } else if (std::abs(deltaResidual) > 1.0e-6 && deltaResidual * previousStep < 0.0) {
                                    // Monotonically contracting fault edge: bounded Aitken/secant extrapolation.
                                    relaxationWeight =
                                        std::clamp(-previousStep / deltaResidual, minimumMonotoneAitkenWeight,
                                                   maximumMonotoneAitkenWeight);
                                }
                            }
                        }
                        const double nextLogViscosity =
                            std::clamp(currentLogViscosity + relaxationWeight * residualLog,
                                       edgeLogFaultFloorViscosity[edgeIndex], edgeLogDamagedViscosity[edgeIndex]);
                        edgePreviousResidualLog[edgeIndex] = residualLog;
                        edgePreviousStepLog[edgeIndex] = nextLogViscosity - currentLogViscosity;

                        const double normalStrainFraction =
                            (strainRate > 1.0e-30) ? std::clamp(normalStrainRate / strainRate, 0.0, 1.0) : 1.0;
                        const double targetNormalStrainWeight = normalStrainFraction * normalStrainFraction;
                        const double positiveConvergence = std::max(0.0, edgeConvergence);
                        const double targetTrenchFactor =
                            edgeSubductionTrenchContrast[edgeIndex] *
                            (positiveConvergence / (positiveConvergence + activeCollisionVelocityScale));
                        const double previousNormalStrainWeight = edgeNormalStrainWeight[edgeIndex];
                        const double previousTrenchFactor = edgeConvergentTrenchFactor[edgeIndex];
                        const double stabilizationRelaxation = (picardIteration == 0U) ? 1.0 : 0.5;
                        const double nextNormalStrainWeight =
                            previousNormalStrainWeight +
                            stabilizationRelaxation * (targetNormalStrainWeight - previousNormalStrainWeight);
                        const double nextTrenchFactor =
                            previousTrenchFactor +
                            stabilizationRelaxation * (targetTrenchFactor - previousTrenchFactor);
                        edgeNormalStrainWeight[edgeIndex] = nextNormalStrainWeight;
                        edgeConvergentTrenchFactor[edgeIndex] = nextTrenchFactor;

                        const bool stabilizationWeightChanged =
                            (std::abs(nextNormalStrainWeight - previousNormalStrainWeight) > 1.0e-3) ||
                            (std::abs(nextTrenchFactor - previousTrenchFactor) > 1.0e-3);
                        if (nextLogViscosity != currentLogViscosity) {
                            edgeLogEffectiveViscosity[edgeIndex] = nextLogViscosity;
                            const double updatedViscosity =
                                std::clamp(std::exp(nextLogViscosity), faultFloorViscosity, damagedViscosity);
                            edgeEffectiveViscosity[edgeIndex] = updatedViscosity;
                            const double yieldedRatio = 1.0 - updatedViscosity / std::max(intactViscosity, 1.0);
                            edgeEffectiveYieldFraction[edgeIndex] =
                                std::clamp(std::max(edgeSeedDamage[edgeIndex], yieldedRatio), 0.0,
                                           columnFracture::maximumDamageValue);
                            edgeViscousStiffness[edgeIndex] = computeEdgeViscousStiffness(edgeIndex);
                        } else if (stabilizationWeightChanged) {
                            edgeViscousStiffness[edgeIndex] = computeEdgeViscousStiffness(edgeIndex);
                        }
                        if (std::abs(nextLogViscosity - edgeLogViscosityAtLastPreconditionerBuild[edgeIndex]) > 0.75) {
                            ++localShiftedEdgeCount;
                        }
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
                chunkShiftedEdgeCount[chunkIndex] = localShiftedEdgeCount;
            });

        double globalMaximumLogChange = 0.0;
        std::size_t currentShiftedEdges = 0U;
        for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
            globalMaximumLogChange = std::max(globalMaximumLogChange, chunkMaximumLogViscosityChange[chunkIndex]);
            currentShiftedEdges += chunkShiftedEdgeCount[chunkIndex];
        }
        finalMaximumLogViscosityChange = globalMaximumLogChange;
        shiftedEdgesSinceRebuild = currentShiftedEdges;

        if (isFinalPicardPass) {
            for (const double value : chunkMaximumTensileStress) {
                maximumTensileStressPascals = std::max(maximumTensileStressPascals, value);
            }
            break;
        }

        // Engage newly yielded subduction trenches mid-Picard without mutating columns.plateVelocity* or
        // columns.slabPull* prior to Picard convergence; reset per-edge Aitken step history cleanly after RHS update.
        if (enableLiveSlabRefresh && picardIteration == 1U) {
            double refreshedMaximumSlabLoad = 0.0;
            detail::evaluateSlabPullForces(columns, refreshedSlabPullForces, refreshedMaximumSlabLoad, workQueue,
                                           edgeEffectiveYieldFraction, &refreshedSlabDragStiffness, false,
                                           workspace.displacementMeters, nullptr);
            slabRefreshModifiedDrag =
                assembleRightHandSideWithSlabPull(refreshedSlabPullForces, refreshedSlabDragStiffness, true);
            std::fill(edgePreviousStepLog.begin(), edgePreviousStepLog.end(), 0.0);
            continue;
        }

        // Skip remaining intermediate passes once either log-viscosity converged globally (< 0.02) OR global L2
        // velocity converged (< 0.40%) across two consecutive post-slab-refresh passes.
        if (picardIteration >= aitkenStartIteration && relativeVelocityChange < 4.0e-3) {
            ++consecutiveConvergedVelocityPasses;
        } else {
            consecutiveConvergedVelocityPasses = 0U;
        }
        const bool nonlinearConverged = (globalMaximumLogChange < 0.02) || (consecutiveConvergedVelocityPasses >= 2U);
        if (nonlinearConverged && picardIteration + 2U < iterationCount &&
            (!enableLiveSlabRefresh || picardIteration >= 2U)) {
            picardIteration = iterationCount - 2U;
        }
    }

    // 4. Gather maximum plate speed and exact per-cell CFL outflow/inflow flux rates in deterministic chunk order.
    auto& chunkMaximumSpeed = scratch.chunkMaximumSpeed;
    auto& chunkMaximumFluxRate = scratch.chunkMaximumFluxRate;
    chunkMaximumSpeed.resize(cellChunkCount);
    chunkMaximumFluxRate.resize(cellChunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, adaptiveCellChunkSize, workQueue,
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

    output.solverIterations = totalSolverIterations;
    output.finalLinearRelativeResidual = finalLinearRelativeResidual;
    output.finalMaximumLogViscosityChange = finalMaximumLogViscosityChange;
    output.maximumTensileStressPascals = maximumTensileStressPascals;
    output.maximumPlateSpeedMetersPerSecond = 0.0;
    output.maximumCellFluxRatePerSecond = 0.0;
    output.plateVelocity3dMetersPerSecond.swap(workspace.displacementMeters);
    output.edgeNormalVelocityMetersPerSecond.swap(edgeNormalVelocityMetersPerSecond);
    output.edgeTectonicStrainRatePerSecond.swap(edgeStrainRatePerSecond);
    output.edgePlasticStrainRatePerSecond.swap(edgePlasticStrainRatePerSecond);
    output.edgeYieldFraction.swap(edgeEffectiveYieldFraction);
    output.edgeRiftOpeningFactor.swap(edgeRiftOpeningFactor);
    output.edgeEffectiveStressPascals.swap(edgeEffectiveStressPascals);
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        output.maximumPlateSpeedMetersPerSecond =
            std::max(output.maximumPlateSpeedMetersPerSecond, chunkMaximumSpeed[chunkIndex]);
        output.maximumCellFluxRatePerSecond =
            std::max(output.maximumCellFluxRatePerSecond, chunkMaximumFluxRate[chunkIndex]);
    }
}

[[nodiscard]] inline PlateVelocitySolveOutput solveThinViscousSheetPlateVelocity(
    const planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> slabPullForcesNewtons,
    double durationSeconds = 0.0, core::WorkQueue* workQueue = nullptr, bool enableLiveSlabRefresh = false,
    std::span<const double> slabDragStiffnessNewtonsSecondsPerMeter = {}) {
    PlateVelocitySolveOutput output{};
    solveThinViscousSheetPlateVelocityInto(columns, slabPullForcesNewtons, output, durationSeconds, workQueue,
                                           enableLiveSlabRefresh, slabDragStiffnessNewtonsSecondsPerMeter);
    return output;
}

} // namespace derivean::simulation::columnTectonics
