#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedContinuum {

// Explicit physical controls and boundary conditions for advancing a StratifiedMatterVolume.
struct StratifiedEvolutionParameters {
    double stepDeltaSeconds = 1.0;
    std::uint32_t percolationSubstepCount = 1U;
    bool enablePercolationAndImbibition = true;
    bool enablePoreFluidSolidification = true;
    bool enableReactiveMineralTransfer = true;
    bool enableStressControlledWeathering = true;
    bool enableOverhangCollapse = true;
    bool enableLateralSeepageOutflow = true;
    bool enableExposedFaceEvaporation = true;
    bool enableArchThrustRelief = true;

    // Optional constant-head basal fluid table boundary condition (for capillary imbibition equilibrium).
    bool enableFixedBasalFluidTable = false;
    double fixedBasalFluidTableElevationMeters = 0.0;

    // Optional uniform top-surface recharge flux (m/s fluid velocity) and dissolved solute concentrations (kg/m^3).
    double topSurfaceRechargeFluxMetersPerSecond = 0.0;
    std::uint32_t topSurfaceRechargeCarrierFluidRowIndex = 0U;
    std::array<double, maximumReactiveSoluteSpeciesCount>
        topSurfaceRechargeSoluteConcentrationsKilogramsPerCubicMeter{};

    // Fraction of weathered exposed-face solid grains exported across the boundary vs deposited locally onto floor
    // talus (0.0 = 100% local gravitational deposition, 1.0 = 100% exported and logged in boundary fluxes).
    double weatheredGrainExportFraction = 0.0;

    // Maximum permitted relative total-mass balance discrepancy before rejecting the candidate step.
    double conservationRelativeTolerance = defaultConservationRelativeTolerance;

    // Optional worker queue for 1T == NT bitwise-deterministic parallel column updates.
    core::WorkQueue* workQueue = nullptr;
};

} // namespace derivean::engine::stratifiedContinuum
