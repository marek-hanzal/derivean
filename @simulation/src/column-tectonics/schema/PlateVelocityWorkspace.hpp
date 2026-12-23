#pragma once

#include "column-fracture/schema/MembraneSolverWorkspace.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Thread-local heap capacity cache overwritten completely on every solveThinViscousSheetPlateVelocity call
// (zero cross-run physical state leakage; eliminates ~16 MB/step of temporary vector allocations on L6).
struct PlateVelocityWorkspace {
    std::vector<double> columnPlumeGravitationalPotentialEnergy;
    std::vector<double> columnCrustAndLidGravitationalPotentialEnergy;
    std::vector<double> columnContinentalSupport;
    std::vector<double> columnGravitationalPotentialEnergyStiffness;
    std::vector<double> cellDragStiffness;
    std::vector<double> cellTotalDragStiffness;
    std::vector<double> cellSolidFraction;
    std::vector<double> cellBrittleThickness;
    std::vector<core::Vector3Double> baseRightHandSideNoSlab;
    columnFracture::MembraneSolverWorkspace membraneWorkspace;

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
    std::vector<double> edgeMeanGravitationalPotentialEnergyStiffness;
    std::vector<double> edgeMinimumGravitationalPotentialEnergyStiffness;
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
    std::vector<std::uint32_t> chunkTopologyShiftedEdgeCount;
    std::vector<std::uint32_t> chunkDragChangedCellCount;
    std::vector<double> edgeLogViscosityAtLastPreconditionerBuild;
    std::vector<double> edgeLogViscosityAtLastTopologyBuild;
    std::vector<double> chunkVelocityDifferenceSquared;
    std::vector<double> chunkVelocityNormSquared;
    std::vector<double> chunkMaximumTensileStress;
    std::vector<double> chunkMaximumSpeed;
    std::vector<double> chunkMaximumFluxRate;

    // Per-edge safeguarded Aitken/secant relaxation history on log(eta_eff) (Aitken 1926): isolates flip-flopping
    // yield-cliff edges (damped secant w in [0.25, 0.55]) from smoothly decaying fault modes (bounded w in
    // [0.50, 1.65]).
    std::vector<double> edgePreviousResidualLog;
    std::vector<double> edgePreviousStepLog;
};

} // namespace derivean::simulation::columnTectonics
