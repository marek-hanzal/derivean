#pragma once

#include <cstdint>

namespace derivean::sandbox {

// Deterministic planetary column placement strategy resolved from the live Sandbox SurfaceRelief.
enum class SandboxChecklistAnchorKind : std::uint8_t {
    GeographicCoordinate = 0U,
    AlpineValleyVantage = 1U,
    AlpineSummitVista = 2U,
    CoastalShelfBisection = 3U,
    ActiveRiverCascade = 4U,
    ShadowedBasaltEscarpment = 5U,
};

// Camera orientation solver applied after resolving the real planetary column anchor and solar clock.
enum class SandboxChecklistCameraAimMode : std::uint8_t {
    PresetAngles = 0U,
    TowardSun = 1U,
    AntiSolarHorizon = 2U,
    TowardEclipsedMoon = 3U,
    TowardNorthAuroralOval = 4U,
};

} // namespace derivean::sandbox
