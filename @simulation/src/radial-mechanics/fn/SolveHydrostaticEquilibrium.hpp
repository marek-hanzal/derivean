#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "radial-mechanics/schema/CellMechanicalMobility.hpp"
#include "radial-mechanics/schema/RadialMechanicsConfiguration.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::radialMechanics {

struct HydrostaticRelaxationSummary {
    double pressureVolumeWorkJoules = 0.0;
    double mechanicalCompressionWorkJoules = 0.0;
    double gravitationalBindingEnergyBeforeJoules = 0.0;
    double gravitationalBindingEnergyAfterJoules = 0.0;
    double gravitationalBindingEnergyChangeJoules = 0.0;
    double meanSurfaceRadiusBeforeMeters = 0.0;
    double meanSurfaceRadiusAfterMeters = 0.0;
    double maximumSurfaceDisplacementMeters = 0.0;
    std::uint32_t iterationCount = 0U;
    std::uint64_t pressureCeilingClampCount = 0U;
    std::uint64_t gravityFloorClampCount = 0U;
    std::uint64_t adiabaticEnergyFloorClampCount = 0U;
};

// Relaxes radial shell boundaries and surface radii into compressible multi-material hydrostatic
// and Airy/Pratt isostatic equilibrium under enclosed-mass self-gravity and degree-2 lunar/solar
// tidal acceleration, accounting consistently for reversible trapezoidal pressure-volume work.
// Parallelized per column via WorkQueue with deterministic compensated reductions.
[[nodiscard]] std::expected<HydrostaticRelaxationSummary, std::string> solveHydrostaticEquilibrium(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    std::span<const CellMechanicalMobility> mobilities, std::span<const double> columnTidalCoefficientsPerSecondSquared,
    std::span<const thermodynamics::ComponentLaw> laws, const RadialMechanicsConfiguration& configuration,
    std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::radialMechanics
