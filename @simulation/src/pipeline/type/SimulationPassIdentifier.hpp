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

    // Independent mantle radiogenic heating passes (#166).
    PlanetRadiogenicHeating = 31U,
    PlanetRadiativeJumpRadiogenicHeating = 32U,

    // Epic #380 / #383: 2-layer dry planetary atmosphere radiative, sensible heat, convective, and outgassing passes.
    PlanetAtmosphereRadiation = 33U,
    PlanetRadiativeJumpAtmosphereRadiation = 34U,

    // Epic #380 / #384: 2-layer SCVT planetary atmosphere finite-volume wind dynamics passes.
    PlanetAtmosphereEdgeFlux = 35U,
    PlanetAtmosphereCellUpdate = 36U,

    // Epic #380 / #385: 2-layer conservative SCVT atmospheric tracer carrier transport & jump passes.
    PlanetAtmosphereTracerEdgeFlux = 37U,
    PlanetAtmosphereTracerLimiter = 38U,
    PlanetAtmosphereTracerCellUpdate = 39U,
    PlanetRadiativeJumpAtmosphereTracer = 40U,
};

constexpr std::uint32_t kMaximumCompiledSimulationGraphPassBitCount = 64U;

constexpr std::uint64_t simulationPassIdentifierBit(SimulationPassIdentifier passIdentifier) noexcept {
    const std::uint32_t bitIndex = static_cast<std::uint32_t>(passIdentifier);
    if (passIdentifier == SimulationPassIdentifier::Custom ||
        bitIndex >= kMaximumCompiledSimulationGraphPassBitCount) {
        return 0ULL;
    }
    return 1ULL << bitIndex;
}

static_assert(
    static_cast<std::uint32_t>(SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereTracer) <
        kMaximumCompiledSimulationGraphPassBitCount,
    "All SimulationPassIdentifier values must fit strictly within the 64-bit CompiledSimulationGraph mask"
);
static_assert(
    simulationPassIdentifierBit(SimulationPassIdentifier::PlanetAtmosphereTracerEdgeFlux) != 0ULL &&
        simulationPassIdentifierBit(SimulationPassIdentifier::PlanetAtmosphereTracerLimiter) != 0ULL &&
        simulationPassIdentifierBit(SimulationPassIdentifier::PlanetAtmosphereTracerCellUpdate) != 0ULL &&
        simulationPassIdentifierBit(SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereTracer) != 0ULL,
    "Every registered atmospheric tracer pass identifier must map to a valid non-zero 64-bit mask bit"
);

} // namespace derivean::simulation::pipeline
