#pragma once

#include <cstdint>

namespace derivean::engine::camera {

// Live GPU-only planetary diagnostic map overlay modes for OrbitalGlobe (3D sphere and 2:1 flat map).
// Active Slice 4.4 modes visualize authoritative GPU planetCellStates and planetMantleLayerStates directly.
// Reserved Slice 5 slots render a clean neutral zero baseline without synthetic procedural noise.
enum class OrbitalDiagnosticOverlayMode : std::uint32_t {
    NaturalSurface = 0U,
    CrustAndLithosphereThickness = 1U,
    ThermalState = 2U,
    BulkDensity = 3U,
    CrustAge = 4U,
    GeothermalFlux = 5U,
    // Reserved extensible Slice 5 (Plate Tectonics & Lithospheric Mechanics) overlay slots:
    LithosphericStress = 6U,
    PlateVelocity = 7U,
    PlasticStrain = 8U,
    FaultDamage = 9U,
    // Surface exploration view only.
    CoolingRelief = 10U,
    LidLoad = 11U,
};

inline constexpr std::uint32_t kActiveOrbitalDiagnosticOverlayCount = 6U;
inline constexpr std::uint32_t kTotalOrbitalDiagnosticOverlayCount = 10U;

inline OrbitalDiagnosticOverlayMode cycleActiveOrbitalDiagnosticOverlayMode(
    OrbitalDiagnosticOverlayMode currentMode,
    bool reverseDirection = false
) noexcept {
    const std::uint32_t currentIndex = static_cast<std::uint32_t>(currentMode);
    if (currentIndex >= kActiveOrbitalDiagnosticOverlayCount) {
        return OrbitalDiagnosticOverlayMode::NaturalSurface;
    }
    const std::uint32_t nextIndex = reverseDirection
        ? ((currentIndex + kActiveOrbitalDiagnosticOverlayCount - 1U) % kActiveOrbitalDiagnosticOverlayCount)
        : ((currentIndex + 1U) % kActiveOrbitalDiagnosticOverlayCount);
    return static_cast<OrbitalDiagnosticOverlayMode>(nextIndex);
}

} // namespace derivean::engine::camera
