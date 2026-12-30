#pragma once

#include "surface-relief/schema/SolidifiedBasaltCrustSample.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer {

// Evaluates solidified, non-glowing polygonal cooling-plate terrace microrelief (buckled pressure ridges, recessed
// contraction seams, and regional wrinkle ridges) with zero-mean elevation balance. Strictly 0.000000 m and
// unmodified albedo when solidifiedWeight <= 0.
[[nodiscard]] SolidifiedBasaltCrustSample evaluateSolidifiedCoolingPlateRelief(
    glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters, std::uint64_t worldCrustSeed, double solidifiedWeight,
    glm::vec3 baseMatteAlbedoRgb, double filterWidthMeters = 0.25, bool elevationOnly = false) noexcept;

// Single zero-drift helper applying solidified cooling-plate relief across orbital globe tiles and authoritative
// planetary elevation samplers.
void applySolidifiedCoolingPlateOverlay(std::span<const float> cellSolidifiedPlateWeight,
                                        const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                        const std::array<double, 3U>& barycentricWeights,
                                        glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
                                        std::uint64_t planetSeed, double& elevationMetersInOut,
                                        glm::vec3* matteAlbedoRgbInOut = nullptr, double filterWidthMeters = 0.25,
                                        std::span<const float> cellLiquidMassFractions = {}) noexcept;

} // namespace derivean::engine::surfaceExplorer
