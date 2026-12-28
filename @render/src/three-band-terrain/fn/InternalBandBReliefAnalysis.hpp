#pragma once

#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "math/fn/Smoothstep.hpp"
#include "three-band-terrain/fn/SynthesizeTileStratigraphicShellBlock.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>
#include <span>

namespace derivean::render::world::detail {

// Evaluates finite-difference local slope magnitudes across the 17x17 Band B relief grid and updates bare bedrock
// exposure where steep relief emerges from macro, regional, or impact-crater morphology with minimal overburden.
inline void evaluateBandBGridSlopesAndBedrockExposure(std::span<const double> surfaceElevationsMeters,
                                                      std::span<BandBSampledNodeRecord> sampledNodes,
                                                      std::uint32_t gridSide, double nodeSpacingMeters,
                                                      double& maximumTileSlopeMagnitudeInOut) noexcept {
    for (std::uint32_t southIndex = 0U; southIndex < gridSide; ++southIndex) {
        const std::uint32_t northNeighbor = southIndex > 0U ? (southIndex - 1U) : 0U;
        const std::uint32_t southNeighbor = std::min(southIndex + 1U, gridSide - 1U);
        const double spanSouth = std::max(1.0, static_cast<double>(southNeighbor - northNeighbor)) * nodeSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < gridSide; ++eastIndex) {
            const std::uint32_t westNeighbor = eastIndex > 0U ? (eastIndex - 1U) : 0U;
            const std::uint32_t eastNeighbor = std::min(eastIndex + 1U, gridSide - 1U);
            const double spanEast = std::max(1.0, static_cast<double>(eastNeighbor - westNeighbor)) * nodeSpacingMeters;
            const double gradientEast =
                (surfaceElevationsMeters[static_cast<std::size_t>(southIndex) * gridSide + eastNeighbor] -
                 surfaceElevationsMeters[static_cast<std::size_t>(southIndex) * gridSide + westNeighbor]) /
                spanEast;
            const double gradientSouth =
                (surfaceElevationsMeters[static_cast<std::size_t>(southNeighbor) * gridSide + eastIndex] -
                 surfaceElevationsMeters[static_cast<std::size_t>(northNeighbor) * gridSide + eastIndex]) /
                spanSouth;
            const double nodeSlopeMagnitude = std::hypot(gradientEast, gradientSouth);
            maximumTileSlopeMagnitudeInOut = std::max(maximumTileSlopeMagnitudeInOut, nodeSlopeMagnitude);
            BandBSampledNodeRecord& node = sampledNodes[static_cast<std::size_t>(southIndex) * gridSide + eastIndex];
            const float steepExposureFromRelief =
                static_cast<float>(simulation::math::evaluateSmoothStep(0.38, 0.72, nodeSlopeMagnitude)) *
                (1.0f - node.overburdenCoverFraction);
            node.bareBedrockExposure = std::max(node.bareBedrockExposure, steepExposureFromRelief);
        }
    }
}

inline void expandBandBTileCurvedBounds(double minimumEast, double maximumEast, double minimumSouth,
                                        double maximumSouth, double minimumElevation, double maximumElevation,
                                        double planetRadiusMeters, glm::vec3& minimumCurvedOut,
                                        glm::vec3& maximumCurvedOut) noexcept {
    minimumCurvedOut = glm::vec3{std::numeric_limits<float>::max()};
    maximumCurvedOut = glm::vec3{-std::numeric_limits<float>::max()};
    for (const double east : {minimumEast, 0.5 * (minimumEast + maximumEast), maximumEast}) {
        for (const double south : {minimumSouth, 0.5 * (minimumSouth + maximumSouth), maximumSouth}) {
            for (const double elevation : {minimumElevation, maximumElevation}) {
                const glm::dvec3 curved = engine::horizonEnvelopePyramid::projectChartPointGnomonicSphereMeters(
                    east, elevation, south, planetRadiusMeters);
                minimumCurvedOut = glm::min(minimumCurvedOut, glm::vec3(curved));
                maximumCurvedOut = glm::max(maximumCurvedOut, glm::vec3(curved));
            }
        }
    }
}

} // namespace derivean::render::world::detail
