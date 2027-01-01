#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::terrain::sparseSdf::detail {

inline constexpr float clipmapThermalEmissionThresholdKelvin = 650.0f;
inline constexpr float opaqueMeltFractionThreshold = 0.05f;

[[nodiscard]] inline core::Vector3Double chartToUnitDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                              double planetRadiusMeters, double eastMeters,
                                                              double southMeters) noexcept {
    const glm::dvec3 unit = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
    return {unit.x, unit.y, unit.z};
}

inline void projectWorldDirectionToChart(const glm::dvec3& worldDirection,
                                         const engine::surfaceExplorer::SurfaceExplorer& explorer, float& eastOut,
                                         float& southOut) noexcept {
    const double east = glm::dot(worldDirection, explorer.east);
    const double south = glm::dot(worldDirection, explorer.south);
    const double length = std::hypot(east, south);
    if (length > 1.0e-6) {
        eastOut = static_cast<float>(east / length);
        southOut = static_cast<float>(south / length);
    }
}

[[nodiscard]] inline std::uint32_t packUnorm8x4FluidChannels(float channel0, float channel1, float channel2,
                                                             float channel3) noexcept {
    const auto quantize = [](float value) noexcept -> std::uint32_t {
        return static_cast<std::uint32_t>(std::lround(std::clamp(value, 0.0f, 1.0f) * 255.0f)) & 0xFFU;
    };
    return quantize(channel0) | (quantize(channel1) << 8U) | (quantize(channel2) << 16U) | (quantize(channel3) << 24U);
}

} // namespace derivean::terrain::sparseSdf::detail
