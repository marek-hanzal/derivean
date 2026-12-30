#pragma once

#include "column-fracture/schema/MembraneSolverWorkspace.hpp"
#include "column-tectonics/schema/CellVelocityGradient2D.hpp"
#include "column-tectonics/schema/PicardPlateEdgeState.hpp"
#include "column-tectonics/schema/StaticPlateEdgeRheology.hpp"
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

    std::vector<double> chunkMaximumLogViscosityChange;
    std::vector<double> chunkLogViscosityChangeSquaredSum;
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
};

} // namespace derivean::simulation::columnTectonics
