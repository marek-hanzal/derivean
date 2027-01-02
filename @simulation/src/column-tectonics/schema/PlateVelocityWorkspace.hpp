#pragma once

#include "column-fracture/schema/MembraneSolverWorkspace.hpp"
#include "column-tectonics/schema/CellVelocityGradient2D.hpp"
#include "column-tectonics/schema/PicardPlateEdgeState.hpp"
#include "column-tectonics/schema/StaticPlateEdgeRheology.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Thread-local heap capacity cache overwritten completely on every solveThinViscousSheetPlateVelocity call
// (zero cross-run physical state leakage; packs per-edge rheology and Picard state into compact AoS streams).
struct PlateVelocityWorkspace {
    std::vector<double> columnPlumeThermalPressureSensitivity;
    std::vector<double> columnCrustAndLidGravitationalPotentialEnergy;
    std::vector<double> columnContinentalSupport;
    std::vector<double> columnGravitationalPotentialEnergyStiffness;
    std::vector<double> cellDragStiffness;
    std::vector<double> cellTotalDragStiffness;
    std::vector<double> cellSolidFraction;
    std::vector<double> cellBrittleThickness;
    std::vector<core::Vector3Double> baseRightHandSideNoSlab;
    columnFracture::MembraneSolverWorkspace membraneWorkspace;

    std::vector<StaticPlateEdgeRheology> staticEdgeRheology;
    std::vector<PicardPlateEdgeState> picardEdgeState;
    std::vector<double> edgeEffectiveYieldFraction;
    std::vector<double> edgeViscousStiffness;
    std::vector<double> edgeStrainRatePerSecond;
    std::vector<double> edgePlasticStrainRatePerSecond;
    std::vector<double> edgeNormalVelocityMetersPerSecond;
    std::vector<double> edgeConvergenceMetersPerSecond;
    std::vector<double> edgeRiftOpeningFactor;
    std::vector<double> edgeEffectiveStressPascals;
    std::vector<CellVelocityGradient2D> intactCellVelocityGradientsPerSecond;
    std::vector<core::Vector3Double> previousPicardVelocity;
    std::vector<core::Vector3Double> committedSlabPullForces;
    std::vector<core::Vector3Double> refreshedSlabPullForces;
    std::vector<double> refreshedSlabDragStiffness;
    std::vector<core::Vector3Double> previousSlabPullResidual;
    std::vector<double> previousSlabRelaxationWeight;
    bool hasPreviousSlabPullResidual = false;

    std::vector<double> chunkMaximumLogViscosityChange;
    std::vector<double> chunkLogViscosityChangeSquaredSum;
    std::vector<std::uint32_t> chunkUnconvergedEdgeCount;
    std::vector<std::uint32_t> chunkShiftedEdgeCount;
    std::vector<std::uint32_t> chunkTopologyShiftedEdgeCount;
    std::vector<std::uint32_t> chunkTopologyRupturedEdgeCount;
    std::vector<std::uint32_t> chunkStabilizationShiftedEdgeCount;
    std::vector<std::uint32_t> chunkDragChangedCellCount;
    std::vector<double> chunkSlabForceDifferenceSquared;
    std::vector<double> chunkSlabForceNormSquared;
    std::vector<double> chunkVelocityDifferenceSquared;
    std::vector<double> chunkVelocityNormSquared;
    std::vector<double> chunkMaximumTensileStress;
    std::vector<double> cellBackArcWeakening;
    std::vector<double> cellBackArcWeakeningScratch;
    std::vector<double> cellBackArcSourceStrength;
    std::vector<double> cellBackArcSourceStrengthScratch;
    std::vector<double> cellBackArcDistanceMeters;
    std::vector<double> cellBackArcDistanceMetersScratch;
    std::vector<core::Vector3Double> cellBackArcTrenchMidpoint;
    std::vector<core::Vector3Double> cellBackArcTrenchMidpointScratch;
    std::vector<std::uint8_t> chunkHasActiveTrench;
    std::vector<double> chunkMaximumSpeed;
    std::vector<double> chunkMaximumFluxRate;

    static constexpr std::size_t andersonHistoryCapacity = 4U;
    static constexpr std::size_t maximumAndersonGramTerms =
        (andersonHistoryCapacity * (andersonHistoryCapacity + 1U)) / 2U + andersonHistoryCapacity + 1U;

    std::vector<double> andersonTargetLogViscosity;
    std::vector<double> andersonDirectTargetViscosity;
    std::vector<std::uint8_t> andersonEdgeFlags;
    std::vector<double> andersonPreviousIterateLog;
    std::vector<double> andersonPreviousResidualLog;
    std::array<std::vector<double>, andersonHistoryCapacity> andersonDeltaIterates;
    std::array<std::vector<double>, andersonHistoryCapacity> andersonDeltaResiduals;
    std::vector<double> chunkAndersonGramScratch;
    std::size_t andersonHistoryCount = 0U;
    std::size_t andersonNextSlot = 0U;
    bool andersonHasPrevious = false;
    double andersonPreviousResidualNormSquared = 0.0;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t minimumEdgeCapacity) noexcept {
        scratchMemory::borrowPooledVector(columnPlumeThermalPressureSensitivity, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(columnCrustAndLidGravitationalPotentialEnergy, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(columnContinentalSupport, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(columnGravitationalPotentialEnergyStiffness, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellDragStiffness, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellTotalDragStiffness, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellSolidFraction, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBrittleThickness, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(baseRightHandSideNoSlab, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(membraneWorkspace.displacementMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(membraneWorkspace.rightHandSideNewtons, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(membraneWorkspace.solution, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(membraneWorkspace.residual, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(membraneWorkspace.preconditioned, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(membraneWorkspace.search, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(membraneWorkspace.action, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(membraneWorkspace.rigidPlateMultigridWorkspace.fineSmoothedSolution,
                                          minimumColumnCapacity);
        for (auto& direction : membraneWorkspace.rigidPlateMultigridWorkspace.flexibleDirections) {
            scratchMemory::borrowPooledVector(direction, minimumColumnCapacity);
        }
        for (auto& actionVector : membraneWorkspace.rigidPlateMultigridWorkspace.flexibleActions) {
            scratchMemory::borrowPooledVector(actionVector, minimumColumnCapacity);
        }
        scratchMemory::borrowPooledVector(edgeEffectiveYieldFraction, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeViscousStiffness, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeStrainRatePerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgePlasticStrainRatePerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeNormalVelocityMetersPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeConvergenceMetersPerSecond, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeRiftOpeningFactor, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(edgeEffectiveStressPascals, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(previousPicardVelocity, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(committedSlabPullForces, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(refreshedSlabPullForces, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(refreshedSlabDragStiffness, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(previousSlabPullResidual, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(previousSlabRelaxationWeight, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBackArcWeakening, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBackArcWeakeningScratch, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBackArcSourceStrength, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBackArcSourceStrengthScratch, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBackArcDistanceMeters, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBackArcDistanceMetersScratch, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBackArcTrenchMidpoint, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cellBackArcTrenchMidpointScratch, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(andersonTargetLogViscosity, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(andersonDirectTargetViscosity, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(andersonEdgeFlags, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(andersonPreviousIterateLog, minimumEdgeCapacity);
        scratchMemory::borrowPooledVector(andersonPreviousResidualLog, minimumEdgeCapacity);
        for (std::size_t slot = 0U; slot < andersonHistoryCapacity; ++slot) {
            scratchMemory::borrowPooledVector(andersonDeltaIterates[slot], minimumEdgeCapacity);
            scratchMemory::borrowPooledVector(andersonDeltaResiduals[slot], minimumEdgeCapacity);
        }
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(columnPlumeThermalPressureSensitivity);
        scratchMemory::returnPooledVector(columnCrustAndLidGravitationalPotentialEnergy);
        scratchMemory::returnPooledVector(columnContinentalSupport);
        scratchMemory::returnPooledVector(columnGravitationalPotentialEnergyStiffness);
        scratchMemory::returnPooledVector(cellDragStiffness);
        scratchMemory::returnPooledVector(cellTotalDragStiffness);
        scratchMemory::returnPooledVector(cellSolidFraction);
        scratchMemory::returnPooledVector(cellBrittleThickness);
        scratchMemory::returnPooledVector(baseRightHandSideNoSlab);
        scratchMemory::returnPooledVector(membraneWorkspace.displacementMeters);
        scratchMemory::returnPooledVector(membraneWorkspace.rightHandSideNewtons);
        scratchMemory::returnPooledVector(membraneWorkspace.solution);
        scratchMemory::returnPooledVector(membraneWorkspace.residual);
        scratchMemory::returnPooledVector(membraneWorkspace.preconditioned);
        scratchMemory::returnPooledVector(membraneWorkspace.search);
        scratchMemory::returnPooledVector(membraneWorkspace.action);
        scratchMemory::returnPooledVector(membraneWorkspace.rigidPlateMultigridWorkspace.fineSmoothedSolution);
        for (auto& direction : membraneWorkspace.rigidPlateMultigridWorkspace.flexibleDirections) {
            scratchMemory::returnPooledVector(direction);
        }
        for (auto& actionVector : membraneWorkspace.rigidPlateMultigridWorkspace.flexibleActions) {
            scratchMemory::returnPooledVector(actionVector);
        }
        scratchMemory::returnPooledVector(edgeEffectiveYieldFraction);
        scratchMemory::returnPooledVector(edgeViscousStiffness);
        scratchMemory::returnPooledVector(edgeStrainRatePerSecond);
        scratchMemory::returnPooledVector(edgePlasticStrainRatePerSecond);
        scratchMemory::returnPooledVector(edgeNormalVelocityMetersPerSecond);
        scratchMemory::returnPooledVector(edgeConvergenceMetersPerSecond);
        scratchMemory::returnPooledVector(edgeRiftOpeningFactor);
        scratchMemory::returnPooledVector(edgeEffectiveStressPascals);
        scratchMemory::returnPooledVector(previousPicardVelocity);
        scratchMemory::returnPooledVector(committedSlabPullForces);
        scratchMemory::returnPooledVector(refreshedSlabPullForces);
        scratchMemory::returnPooledVector(refreshedSlabDragStiffness);
        scratchMemory::returnPooledVector(previousSlabPullResidual);
        scratchMemory::returnPooledVector(previousSlabRelaxationWeight);
        scratchMemory::returnPooledVector(cellBackArcWeakening);
        scratchMemory::returnPooledVector(cellBackArcWeakeningScratch);
        scratchMemory::returnPooledVector(cellBackArcSourceStrength);
        scratchMemory::returnPooledVector(cellBackArcSourceStrengthScratch);
        scratchMemory::returnPooledVector(cellBackArcDistanceMeters);
        scratchMemory::returnPooledVector(cellBackArcDistanceMetersScratch);
        scratchMemory::returnPooledVector(cellBackArcTrenchMidpoint);
        scratchMemory::returnPooledVector(cellBackArcTrenchMidpointScratch);
        scratchMemory::returnPooledVector(andersonTargetLogViscosity);
        scratchMemory::returnPooledVector(andersonDirectTargetViscosity);
        scratchMemory::returnPooledVector(andersonEdgeFlags);
        scratchMemory::returnPooledVector(andersonPreviousIterateLog);
        scratchMemory::returnPooledVector(andersonPreviousResidualLog);
        for (std::size_t slot = 0U; slot < andersonHistoryCapacity; ++slot) {
            scratchMemory::returnPooledVector(andersonDeltaIterates[slot]);
            scratchMemory::returnPooledVector(andersonDeltaResiduals[slot]);
        }
    }
};

} // namespace derivean::simulation::columnTectonics
