#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/schema/PicardPlateEdgeState.hpp"
#include "column-tectonics/schema/PlateDrivingForcePreparation.hpp"
#include "column-tectonics/schema/PlateEdgeKinematics.hpp"
#include "column-tectonics/schema/PlatePicardEdgeUpdateSummary.hpp"
#include "column-tectonics/schema/PlateVelocitySolveOutput.hpp"
#include "column-tectonics/schema/PlateVelocityWorkspace.hpp"
#include "column-tectonics/schema/StaticPlateEdgeRheology.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics::detail {

inline constexpr double activeCollisionVelocityScaleMetersPerSecond = 0.005 / chronology::secondsPerJulianYear;

// Scales the rigid-plate AMG topology rupture rebuild threshold with mesh edge count (0.5% of edges, floor 24)
// so L5+ solves do not rebuild the full aggregation hierarchy on 0.08% edge fluctuations.
[[nodiscard]] inline constexpr std::size_t computeTopologyRuptureRebuildThreshold(std::size_t edgeCount) noexcept {
    return std::max<std::size_t>(24U, edgeCount / 200U);
}

[[nodiscard]] inline double computeSolidYieldGate(double meanSolid) noexcept {
    const double ramp = std::clamp((meanSolid - 0.15) / 0.20, 0.0, 1.0);
    return ramp * ramp * (3.0 - 2.0 * ramp);
}

// Exact 0.0 on divergent or zero-convergence rifting edges and smooth C^1 ramp to 1.0 on physical convergent
// thickening edges so floating-point sign noise on stationary interiors never chatters during Picard iterations.
[[nodiscard]] inline double computeTargetConvergentThickeningWeight(double edgeConvergenceMetersPerSecond) noexcept {
    return math::evaluateSmoothStep(0.0, convergentThickeningVelocityRampMetersPerSecond,
                                    edgeConvergenceMetersPerSecond);
}

[[nodiscard]] inline PlateEdgeKinematics evaluatePlateEdgeKinematics(
    const StaticEdgeShearEntry& shearEntry, const core::Vector3Double* velocityData,
    const CellVelocityGradient2D* velocityGradientData) noexcept {
    const std::uint32_t firstCell = shearEntry.firstCellIndex;
    const std::uint32_t secondCell = shearEntry.secondCellIndex;
    const double velocityFromFirst =
        core::computeDotProduct(velocityData[firstCell], shearEntry.outwardTangentFromFirst);
    const double velocityFromSecond =
        core::computeDotProduct(velocityData[secondCell], shearEntry.outwardTangentFromSecond);
    const double edgeConvergence = velocityFromFirst + velocityFromSecond;
    const double normalStrainRate = std::abs(edgeConvergence) * shearEntry.inverseCenterDistanceMeters;
    const double strainRate = computeKillingInvariantEdgeStrainRateFast(shearEntry, firstCell, secondCell, velocityData,
                                                                        velocityGradientData, normalStrainRate);
    return PlateEdgeKinematics{
        .velocityFromFirstMetersPerSecond = velocityFromFirst,
        .velocityFromSecondMetersPerSecond = velocityFromSecond,
        .edgeConvergenceMetersPerSecond = edgeConvergence,
        .normalStrainRatePerSecond = normalStrainRate,
        .strainRatePerSecond = strainRate,
    };
}

// Pairwise antisymmetric Molnar & Lyon-Caen (1988) lithospheric topographic support: subtracts the higher-potential
// side's integrated brittle+olivine support from |Delta U_GPE| smoothly so intact passive margins do not slump while
// unsupported crustal relief drives exact action-reaction gravity-current forcing.
[[nodiscard]] inline double computeEffectiveCrustAndLidPotentialDeltaNewtonsPerMeter(
    double firstPotentialNewtonsPerMeter, double secondPotentialNewtonsPerMeter, double firstSupportNewtonsPerMeter,
    double secondSupportNewtonsPerMeter) noexcept {
    const double crustAndLidDelta = firstPotentialNewtonsPerMeter - secondPotentialNewtonsPerMeter;
    if (crustAndLidDelta == 0.0) {
        return 0.0;
    }
    const double higherSupport = crustAndLidDelta > 0.0 ? firstSupportNewtonsPerMeter : secondSupportNewtonsPerMeter;
    if (!(higherSupport > 0.0)) {
        return crustAndLidDelta;
    }
    const double absoluteDelta = std::abs(crustAndLidDelta);
    const double excessMagnitude =
        planetColumns::smoothExcessAboveThreshold(absoluteDelta, higherSupport, 0.10 * higherSupport);
    const double boundedExcess = std::min(excessMagnitude, absoluteDelta);
    return crustAndLidDelta > 0.0 ? boundedExcess : -boundedExcess;
}

// L-stable backward-Euler Kaus, Muhlhaus & May (2010) theta = 1.0 free-surface GPE stabilization weighted by the
// normal-strain fraction (zero artificial dt-dependent shear viscosity on pure strike-slip transform faults),
// convergence-gated so ruptured divergent uniform continental rifts drop smoothly to intactFraction^2 (zero rift glue)
// while convergent thickening retains an attenuated fault floor (0.20 + 0.80 * intactFraction^2), unsupported steep
// crustal GPE gradients restore full theta = 1.0 L-stability, trench-gated so continental stiffness never leaks onto
// oceanic subduction trenches, and capped at <= 2 * eta_intact * H_L.
[[nodiscard]] inline double computeEdgeGravitationalPotentialEnergyStabilizationViscosityMeters(
    const StaticPlateEdgeRheology& staticEdge, const PicardPlateEdgeState& edgeState, double effectiveYieldFraction,
    double stabilizationDurationSeconds) noexcept {
    const double intactFraction = std::clamp(1.0 - effectiveYieldFraction, 0.0, 1.0);
    const double intactWeight = intactFraction * intactFraction;
    const double trenchFactor = edgeState.convergentTrenchFactor;
    const double effectiveThickenedWeight =
        staticEdge.maximumThickenedCrustWeight + trenchFactor * staticEdge.deltaThickenedCrustWeight;
    const double effectiveGravitationalPotentialEnergyStiffness =
        staticEdge.meanGravitationalPotentialEnergyStiffness +
        trenchFactor * staticEdge.deltaGravitationalPotentialEnergyStiffness;
    const double convergentThickenedWeight = edgeState.convergentThickeningWeight * effectiveThickenedWeight *
                                             (convergentThickenedFaultStabilizationFloor +
                                              (1.0 - convergentThickenedFaultStabilizationFloor) * intactWeight);
    const double normalWeightedGate = std::max(intactWeight, convergentThickenedWeight) * edgeState.normalStrainWeight;
    const double unsupportedCollapseWeight =
        effectiveThickenedWeight * staticEdge.unsupportedGravitationalPotentialEnergyCollapseWeight;
    const double effectiveStabilizationGate = std::max(normalWeightedGate, unsupportedCollapseWeight);
    const double rawStabilizationViscosityMeters = stabilizationDurationSeconds * staticEdge.meanSolid *
                                                   effectiveStabilizationGate *
                                                   effectiveGravitationalPotentialEnergyStiffness;
    return std::min(rawStabilizationViscosityMeters, staticEdge.maximumStabilizationViscosityMeters);
}

// Exact 2*(1+nu)/(1-nu) = 4.0 sheet factor for nu = 1/3 Cauchy triangular central-force lattice matching incompressible
// 2D thin-viscous-sheet shear 2*eta*H_L (England & McKenzie 1982; Ostoja-Starzewski 2002).
[[nodiscard]] inline double computeEdgeViscousStiffness(const StaticPlateEdgeRheology& staticEdge,
                                                        const PicardPlateEdgeState& edgeState,
                                                        double effectiveYieldFraction,
                                                        double stabilizationDurationSeconds) noexcept {
    const double stabilizationViscosityMeters = computeEdgeGravitationalPotentialEnergyStabilizationViscosityMeters(
        staticEdge, edgeState, effectiveYieldFraction, stabilizationDurationSeconds);
    return (staticEdge.fourMeanSolidLithosphere * edgeState.effectiveViscosityPascalSeconds +
            stabilizationViscosityMeters) *
           staticEdge.geometryFactor;
}

// Module-shared thread_local PlateVelocityWorkspace reused by SolvePlateVelocity and EvaluateSecularPlateKinematics
// to eliminate duplicate ~20-25 MB workspace residency without altering Picard or AMG topology state.
[[nodiscard]] PlateVelocityWorkspace& acquireThreadLocalPlateVelocityWorkspace() noexcept;

inline void snapshotPreconditionerReferenceViscosity(std::size_t edgeCount, std::size_t edgeChunkSize,
                                                     bool recordTopologyReference, bool recordPreconditionerReference,
                                                     PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue) {
    if (!recordTopologyReference && !recordPreconditionerReference) {
        return;
    }
    auto* edgeStates = workspace.picardEdgeState.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const double logViscosity = edgeStates[edgeIndex].logEffectiveViscosity;
                if (recordTopologyReference) {
                    edgeStates[edgeIndex].logViscosityAtLastTopologyBuild = logViscosity;
                }
                if (recordPreconditionerReference) {
                    edgeStates[edgeIndex].logViscosityAtLastPreconditionerBuild = logViscosity;
                }
            }
        });
}

inline void resetPicardStepHistory(std::size_t edgeCount, std::size_t edgeChunkSize, PlateVelocityWorkspace& workspace,
                                   core::WorkQueue* workQueue) {
    workspace.andersonHistoryCount = 0U;
    workspace.andersonNextSlot = 0U;
    workspace.andersonHasPrevious = false;
    workspace.andersonPreviousResidualNormSquared = 0.0;
    auto* edgeStates = workspace.picardEdgeState.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                edgeStates[edgeIndex].previousStepLog = 0.0;
            }
        });
}

struct PlateRheologyEnvironment {
    double dryYieldStiffeningMultiplier = 1.0;
    double meanMantleTemperatureKelvin = 1600.0;
    double planetaryHydrationFraction = 1.0;
};

[[nodiscard]] PlateRheologyEnvironment computePlateRheologyEnvironment(const planetColumns::PlanetColumns& columns,
                                                                       std::size_t adaptiveCellChunkSize,
                                                                       std::size_t cellChunkCount,
                                                                       core::WorkQueue* workQueue);

[[nodiscard]] PlateDrivingForcePreparation preparePlateDrivingForcesAndWarmStart(
    const planetColumns::PlanetColumns& columns, std::size_t adaptiveCellChunkSize, std::size_t cellChunkCount,
    PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

struct SlabRightHandSideUpdate {
    bool significantDragChange = false;
    double relativeSlabForceChange = 0.0;
};

[[nodiscard]] SlabRightHandSideUpdate assembleRightHandSideWithSlabPull(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const core::Vector3Double> activeSlabPullForces,
    std::span<const double> activeSlabDragStiffness, bool detectSignificantChange, double slabRelaxationWeight,
    std::size_t adaptiveCellChunkSize, std::size_t cellChunkCount, PlateVelocityWorkspace& workspace,
    core::WorkQueue* workQueue);

void evaluateStaticPlateEdgeRheology(const planetColumns::PlanetColumns& columns, double dryYieldStiffeningMultiplier,
                                     double planetMeanMantleTemperatureKelvin, std::size_t adaptiveEdgeChunkSize,
                                     PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue);

struct InitializedPlateVelocitySystem {
    bool canReuseTopology = false;
    std::size_t initialTopologyShiftedEdgeCount = 0U;
    std::size_t initialTopologyRupturedEdgeCount = 0U;
};

[[nodiscard]] InitializedPlateVelocitySystem initializePlateVelocitySystem(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const StaticStrainRateGeometry& strainRateGeometry,
    bool hasCommittedPlateVelocity, bool reusePreviousHierarchyTopology, double stabilizationDurationSeconds,
    std::size_t adaptiveEdgeChunkSize, std::size_t cellChunkCount, std::size_t edgeChunkCount,
    PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue);

[[nodiscard]] PlatePicardEdgeUpdateSummary evaluateAndUpdatePlatePicardRheology(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const StaticStrainRateGeometry& strainRateGeometry,
    std::uint32_t picardIteration, bool isFinalPicardPass, bool enableAndersonAccelerationOnThisPass,
    bool usePreSlabRefreshUnderRelaxation, double stabilizationDurationSeconds, std::size_t adaptiveEdgeChunkSize,
    std::size_t edgeChunkCount, PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue,
    bool freezeStabilizationWeights = false);

[[nodiscard]] double evaluateFinalPicardEdgeChunk(
    std::size_t beginEdge, std::size_t endEdge, const StaticEdgeShearEntry* edgeShearEntries,
    const core::Vector3Double* velocityData, const CellVelocityGradient2D* velocityGradientData,
    const StaticPlateEdgeRheology* staticEdges, const PicardPlateEdgeState* edgeStates,
    const double* effectiveYieldPointer, double stabilizationDurationSeconds, PlateVelocityWorkspace& workspace,
    double& localMaximumLogChangeOut) noexcept;

[[nodiscard]] double clampProjectAndMeasurePicardVelocityChange(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t adaptiveCellChunkSize, std::size_t cellChunkCount,
    bool measureRelativeVelocityChange, PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue);

void finalizePlateVelocityOutput(const world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t adaptiveCellChunkSize,
                                 std::size_t cellChunkCount, std::uint32_t totalSolverIterations,
                                 std::uint32_t executedPicardIterations, double finalLinearRelativeResidual,
                                 double finalMaximumLogViscosityChange, double maximumTensileStressPascals,
                                 PlateVelocityWorkspace& workspace, PlateVelocitySolveOutput& output,
                                 core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnTectonics::detail
