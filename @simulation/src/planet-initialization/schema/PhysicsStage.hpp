#pragma once

#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::simulation::planetInitialization {

// Bottom-up planetary physics verification stage ladder (Stage 0 -> Stage 6).
// Stage 6 (FullImpacts) is the production default with 100% of physical processes active.
enum class PhysicsStage : std::uint8_t {
    StaticHydrostatic = 0,       // Stage 0: radial gravity/hydrostatic equilibrium only
    PureThermalCooling = 1,      // Stage 1: + conduction, radiogenic/solar/tidal heat, Stefan radiative cooling
    MantleConvection = 2,        // Stage 2: + 3D mantle convection & core-mantle settling
    PrimaryMeltBasalt = 3,       // Stage 3: + buoyant melt ascent, primary basalt emplacement, surface lava transport
    ThinShellPlates = 4,         // Stage 4: + 2D thin-shell plates, damage, Zalesak FCT advection, ridge decompression
    SubductionAndContinents = 5, // Stage 5: + subduction, Helmholtz slab pull, arcs, continents, keels, channel flow
    FullImpacts = 6,             // Stage 6 (default): + bolides & impact cratering
};

inline constexpr std::uint8_t minimumPhysicsStageValue = 0U;
inline constexpr std::uint8_t maximumPhysicsStageValue = 6U;

[[nodiscard]] constexpr bool isValidPhysicsStageValue(std::uint64_t value) noexcept {
    return value <= static_cast<std::uint64_t>(maximumPhysicsStageValue);
}

[[nodiscard]] constexpr bool isThermalEvolutionEnabled(PhysicsStage stage) noexcept {
    return static_cast<std::uint8_t>(stage) >= static_cast<std::uint8_t>(PhysicsStage::PureThermalCooling);
}

[[nodiscard]] constexpr bool isMantleConvectionEnabled(PhysicsStage stage) noexcept {
    return static_cast<std::uint8_t>(stage) >= static_cast<std::uint8_t>(PhysicsStage::MantleConvection);
}

[[nodiscard]] constexpr bool isPrimaryMeltEnabled(PhysicsStage stage) noexcept {
    return static_cast<std::uint8_t>(stage) >= static_cast<std::uint8_t>(PhysicsStage::PrimaryMeltBasalt);
}

[[nodiscard]] constexpr bool isThinShellPlatesEnabled(PhysicsStage stage) noexcept {
    return static_cast<std::uint8_t>(stage) >= static_cast<std::uint8_t>(PhysicsStage::ThinShellPlates);
}

[[nodiscard]] constexpr bool isSubductionAndContinentsEnabled(PhysicsStage stage) noexcept {
    return static_cast<std::uint8_t>(stage) >= static_cast<std::uint8_t>(PhysicsStage::SubductionAndContinents);
}

[[nodiscard]] constexpr bool isCrustalImpactsEnabled(PhysicsStage stage) noexcept {
    return static_cast<std::uint8_t>(stage) >= static_cast<std::uint8_t>(PhysicsStage::FullImpacts);
}

[[nodiscard]] constexpr PhysicsStage minimumPhysicsStage(PhysicsStage first, PhysicsStage second) noexcept {
    return static_cast<std::uint8_t>(first) <= static_cast<std::uint8_t>(second) ? first : second;
}

[[nodiscard]] constexpr std::string_view physicsStageKey(PhysicsStage stage) noexcept {
    switch (stage) {
    case PhysicsStage::StaticHydrostatic:
        return "staticHydrostatic";
    case PhysicsStage::PureThermalCooling:
        return "pureThermalCooling";
    case PhysicsStage::MantleConvection:
        return "mantleConvection";
    case PhysicsStage::PrimaryMeltBasalt:
        return "primaryMeltBasalt";
    case PhysicsStage::ThinShellPlates:
        return "thinShellPlates";
    case PhysicsStage::SubductionAndContinents:
        return "subductionAndContinents";
    case PhysicsStage::FullImpacts:
        return "fullImpacts";
    }
    return "fullImpacts";
}

[[nodiscard]] constexpr std::string_view physicsStageShortLabel(PhysicsStage stage) noexcept {
    switch (stage) {
    case PhysicsStage::StaticHydrostatic:
        return "Stage 0: Static";
    case PhysicsStage::PureThermalCooling:
        return "Stage 1: Thermal";
    case PhysicsStage::MantleConvection:
        return "Stage 2: Mantle";
    case PhysicsStage::PrimaryMeltBasalt:
        return "Stage 3: Basalt";
    case PhysicsStage::ThinShellPlates:
        return "Stage 4: Plates";
    case PhysicsStage::SubductionAndContinents:
        return "Stage 5: Continents";
    case PhysicsStage::FullImpacts:
        return "Stage 6: Full";
    }
    return "Stage 6: Full";
}

[[nodiscard]] constexpr std::string_view physicsStageDescription(PhysicsStage stage) noexcept {
    switch (stage) {
    case PhysicsStage::StaticHydrostatic:
        return "Radial gravity and hydrostatic equilibrium only (zero cooling, convection, plates, or impacts).";
    case PhysicsStage::PureThermalCooling:
        return "Adds conduction, radiogenic/solar/tidal heating, and Stefan radiative cooling.";
    case PhysicsStage::MantleConvection:
        return "Adds 3D mantle convection and core-mantle buoyancy settling (zero melt extraction or plates).";
    case PhysicsStage::PrimaryMeltBasalt:
        return "Adds buoyant melt ascent, primary basalt emplacement, and surface lava transport.";
    case PhysicsStage::ThinShellPlates:
        return "Adds 2D visco-plastic plates, plastic damage, Zalesak FCT advection, and ridge decompression.";
    case PhysicsStage::SubductionAndContinents:
        return "Adds subduction, Helmholtz slab pull, arcs, felsic continents, cratonic keels, and channel flow.";
    case PhysicsStage::FullImpacts:
        return "Full production physics including bolides, impact cratering, and 3D mass/energy closure.";
    }
    return "Full production physics including bolides, impact cratering, and 3D mass/energy closure.";
}

[[nodiscard]] constexpr std::optional<PhysicsStage> parsePhysicsStageKey(std::string_view key) noexcept {
    for (std::uint8_t index = minimumPhysicsStageValue; index <= maximumPhysicsStageValue; ++index) {
        const auto candidate = static_cast<PhysicsStage>(index);
        if (physicsStageKey(candidate) == key) {
            return candidate;
        }
    }
    return std::nullopt;
}

} // namespace derivean::simulation::planetInitialization
