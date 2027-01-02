#pragma once

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/schema/ShearDiscontinuityPlane.hpp"
#include "mesoscale-incision/constant/MesoscaleIncisionConstants.hpp"

#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::mesoscaleIncision {

// Configuration for the ~16 m stratified differential incision and subsurface seepage tile solver.
struct MesoscaleIncisionParameters {
    std::uint32_t coreSideCells = mesoscaleDefaultCoreSideCells;
    std::uint32_t apronCells = mesoscaleDefaultApronCells;
    double nodeSpacingMeters = mesoscaleReferenceNodeSpacingMeters;
    std::uint32_t evolutionStepCount = defaultMesoscaleEvolutionSteps;
    double stepDurationYears = defaultMesoscaleStepDurationYears;
    double carrierFluidDensityKilogramsPerCubicMeter = defaultCarrierFluidDensityKilogramsPerCubicMeter;
    double carrierFluidDynamicViscosityPascalSeconds = defaultCarrierFluidDynamicViscosityPascalSeconds;
    double surfaceGravityMetersPerSecondSquared = defaultSurfaceGravityMetersPerSecondSquared;
    double rechargeInfiltrationFraction = defaultRechargeInfiltrationFraction;
    double planetRadiusMeters = brittleDiscontinuity::referencePlanetRadiusMeters;
    std::uint64_t worldSeed = brittleDiscontinuity::defaultStructuralSeed;
    bool enableShellLatticeDiscontinuities = true;
    bool enableSeepageSappingCoupling = true;
    bool useFixedHeadOuterBoundary = true;
    std::span<const brittleDiscontinuity::ShearDiscontinuityPlane> explicitDiscontinuityPlanes{};
    derivean::core::WorkQueue* workQueue = nullptr;
};

} // namespace derivean::engine::mesoscaleIncision
