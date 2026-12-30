#pragma once

#include "surface-relief/schema/SolidifiedBasaltCrustSample.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer {

// Derives the persistent world-fixed basalt crust seed strictly from planetSeed so solidified basaltic plates and
// ocean wave fields stay deterministically anchored in spherical coordinates across simulation revisions.
[[nodiscard]] inline std::uint64_t derivePlanetaryBasaltCrustSeed(std::uint64_t planetSeed) noexcept {
    return 0x4D41474D413031ULL ^ planetSeed;
}

[[nodiscard]] inline double smoothSurfaceRamp(double value, double edgeStart, double edgeEnd) noexcept {
    const double span = edgeEnd - edgeStart;
    if (!(span > 0.0)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeStart) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// Evaluates solidified, non-glowing flood-basalt plate/raft microrelief (buckled pressure ridges, recessed quenched
// contraction seams, and regional wrinkle ridges) with zero-mean elevation balance. Strictly 0.000000 m and unmodified
// albedo when solidifiedWeight <= 0.
[[nodiscard]] SolidifiedBasaltCrustSample evaluateSolidifiedBasaltCrust(
    glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters, std::uint64_t worldCrustSeed, double solidifiedWeight,
    glm::vec3 baseMatteAlbedoRgb, double filterWidthMeters = 0.25, bool elevationOnly = false) noexcept;

// Single zero-drift helper applying solidified basalt crust relief across orbital globe tiles and authoritative
// planetary elevation samplers.
void applySolidifiedBasaltCrustOverlay(std::span<const float> cellSolidifiedBasaltCrustWeight,
                                       const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                       const std::array<double, 3U>& barycentricWeights,
                                       glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
                                       std::uint64_t planetSeed, double& elevationMetersInOut,
                                       glm::vec3* matteAlbedoRgbInOut = nullptr, double filterWidthMeters = 0.25,
                                       std::span<const float> cellLiquidMassFractions = {}) noexcept;

} // namespace derivean::engine::surfaceExplorer
