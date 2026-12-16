#pragma once

#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Material-agnostic conservative finite-volume gravity-current relaxation step (Huppert 1982 lubrication limit capped
// by shallow-water inertial discharge, matching @simulation/src/crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent).
// Mobility is driven strictly by per-cell EOS fluid density, effective viscosity, surface gravity, and step duration.
void stepConservativeSurfaceFluidGravityCurrent(
    std::uint32_t sideCells, double gravityMetersPerSecondSquared, double stepDurationSeconds,
    std::span<const float> cellSpacingMetersU, std::span<const float> cellSpacingMetersV,
    std::span<const float> cellAreaSquareMeters, std::span<const float> fluidDensityKilogramsPerCubicMeter,
    std::span<const float> effectiveViscosityPascalSeconds, std::vector<float>& elevationMetersInOut,
    std::vector<float>& emplacedFluidThicknessMetersInOut, ConservativeHillslopeScratch& scratch,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
