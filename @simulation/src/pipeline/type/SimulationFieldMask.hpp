#pragma once

#include <cstdint>

namespace derivean::simulation::pipeline {

// Strongly-typed authoritative simulation field ownership bitmask for compile/startup Pass DAG verification.
enum class SimulationFieldMask : std::uint32_t {
    None             = 0U,
    FluidDepth       = 1U << 0U,
    Momentum         = 1U << 1U,
    TotalEnthalpy    = 1U << 2U,
    Temperature      = 1U << 3U,
    SolidFraction    = 1U << 4U,
    MaterialPhase    = 1U << 5U,
    BedrockElevation = 1U << 6U,
    RadiativeBudget  = 1U << 7U,
    SimulationClock         = 1U << 9U,
    MantleThermalReservoir     = 1U << 10U,
    CrustThickness             = 1U << 11U,
    PlanetaryAtmosphere        = 1U << 12U,
    PlanetaryAtmosphereTracer  = 1U << 13U,
};

constexpr SimulationFieldMask operator|(SimulationFieldMask left, SimulationFieldMask right) noexcept {
    return static_cast<SimulationFieldMask>(static_cast<std::uint32_t>(left) | static_cast<std::uint32_t>(right));
}

constexpr SimulationFieldMask operator&(SimulationFieldMask left, SimulationFieldMask right) noexcept {
    return static_cast<SimulationFieldMask>(static_cast<std::uint32_t>(left) & static_cast<std::uint32_t>(right));
}

constexpr SimulationFieldMask operator~(SimulationFieldMask mask) noexcept {
    return static_cast<SimulationFieldMask>(~static_cast<std::uint32_t>(mask));
}

constexpr bool hasSimulationField(SimulationFieldMask mask, SimulationFieldMask flag) noexcept {
    return (static_cast<std::uint32_t>(mask) & static_cast<std::uint32_t>(flag)) != 0U;
}

} // namespace derivean::simulation::pipeline
