#pragma once

#include <cstdint>

namespace derivean::simulation::pipeline {

// Strongly-typed identifiers for every pass in the validated production GPU simulation plans.
enum class SimulationPassIdentifier : std::uint8_t {
    Custom = 0U,

    // Global planetary continuum step passes.
    PlanetEdgeFlux = 1U,
    PlanetMantleLateralDiffusion = 2U,
    PlanetContinuumAdvection = 3U,
    PlanetRadiativeCooling = 4U,
    PlanetSolarInsolation = 5U,
    PlanetInteriorGeothermal = 6U,
    PlanetThermodynamicEquilibration = 7U,
    PlanetCoriolisRotation = 8U,
    PlanetRheologyDrag = 9U,
    PlanetCrustalDifferentiationAndIsostasy = 10U,

    // Global planetary radiative and deep-time jump passes.
    PlanetRadiativeJumpMantleLateralDiffusion = 11U,
    PlanetRadiativeCoolingJump = 12U,
    PlanetSolarInsolationJump = 13U,
    PlanetInteriorGeothermalJump = 14U,
    PlanetRadiativeJumpThermodynamicEquilibration = 15U,
    PlanetRadiativeJumpDifferentiationAndIsostasy = 16U,

    // Local 4-domain AMR surface continuum and thermal step passes.
    SurfaceContinuumStep = 17U,
    SurfaceThermodynamicEquilibration = 18U,
    SurfaceCoriolisRotation = 19U,
    SurfaceRheologyDrag = 20U,
    SurfaceTwoWayCoupling = 21U,
    SurfaceCouplingThermodynamicEquilibration = 22U,
    SurfaceCouplingReflux = 23U,
    SurfaceRefluxThermodynamicEquilibration = 24U,
    SurfaceRadiativeCooling = 25U,
    SurfaceSolarInsolation = 26U,
    SurfaceInteriorGeothermal = 27U,
    SurfaceRadiativeThermodynamicEquilibration = 28U,
    SurfaceAnchorInteriorStep = 29U,
    SurfaceAnchorInteriorEquilibration = 30U,

    // Independent mantle radiogenic heating passes (#166).
    PlanetRadiogenicHeating = 31U,
    PlanetRadiativeJumpRadiogenicHeating = 32U,
};

constexpr std::uint64_t simulationPassIdentifierBit(SimulationPassIdentifier passIdentifier) noexcept {
    const std::uint32_t bitIndex = static_cast<std::uint32_t>(passIdentifier);
    if (passIdentifier == SimulationPassIdentifier::Custom || bitIndex >= 64U) {
        return 0ULL;
    }
    return 1ULL << bitIndex;
}

} // namespace derivean::simulation::pipeline
