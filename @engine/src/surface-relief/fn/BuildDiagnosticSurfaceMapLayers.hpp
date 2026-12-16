#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "surface-relief/schema/DiagnosticSurfaceLayerData.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <span>
#include <string>

namespace derivean::engine::surfaceExplorer {

enum class ScalarDiagnosticPalette : std::uint8_t {
    Thermal = 0,
    Mineral = 1,
    Pressure = 2,
    Liquid = 3,
    HypsometricElevation = 4,
    StrainAndDamage = 5,
};

[[nodiscard]] DiagnosticSurfaceLayerData buildScalarDiagnosticLayer(std::string label, std::string unit,
                                                                    std::span<const double> values,
                                                                    ScalarDiagnosticPalette palette);

// Perceptual hypsometric elevation map directly from authoritative orbital elevations (L_surface + macro craters).
[[nodiscard]] DiagnosticSurfaceLayerData buildElevationDiagnosticLayer(std::span<const double> elevationsMeters);

// Horizontal crustal motion map encoding motion azimuth as a perceptually uniform OKLab cyclic hue modulated by speed
// magnitude in centimeters per year (static regions remain dark neutral slate; coherent moving blocks glow vividly).
[[nodiscard]] DiagnosticSurfaceLayerData buildCrustalMotionDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

// Dark-background luminous strain-rate & brittle-damage map highlighting active faults, rifts, and shear sutures as
// high-contrast glowing veins across both the 3D globe and 2:1 flat map.
[[nodiscard]] DiagnosticSurfaceLayerData buildCrustalStrainDiagnosticLayer(
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, std::uint32_t cellCount);

} // namespace derivean::engine::surfaceExplorer
