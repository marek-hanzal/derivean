#pragma once

#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

struct CrossFaceBlendCandidate {
    std::uint8_t faceIndex = 0U;
    std::uint32_t tileX = 0U;
    std::uint32_t tileY = 0U;
    double coordinateU = 0.0;
    double coordinateV = 0.0;
    double normalizedWeight = 1.0;
};

[[nodiscard]] inline double smoothstepZeroOne(double value) noexcept {
    const double clamped = std::clamp(value, 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

// Collects 1 face on >98% of the sphere, or 2-3 symmetric C^1-blended faces within 4 core cells of cube edges/corners.
[[nodiscard]] inline std::uint32_t collectCrossFaceBlendCandidates(
    const core::Vector3Double& unitDirection, std::uint32_t gridResolution,
    std::array<CrossFaceBlendCandidate, 3U>& candidatesOut) noexcept {
    if (gridResolution == 0U) {
        return 0U;
    }
    const double blendMargin = (2.0 / static_cast<double>(gridResolution)) *
                               (cubeFaceEdgeBlendCells / static_cast<double>(regionalTileCoreSideCells));
    const auto primary = simulation::crustalImpacts::projectUnitDirectionToCubeSphereFace(unitDirection);
    const std::uint32_t maximumTileIndex = gridResolution - 1U;
    const auto quantizeTileIndex = [&](double coordinate) noexcept -> std::uint32_t {
        const double scaled = 0.5 * (coordinate + 1.0) * static_cast<double>(gridResolution);
        return std::min(static_cast<std::uint32_t>(std::max(scaled, 0.0)), maximumTileIndex);
    };

    const double primaryEdgeMargin = 1.0 - std::max(std::abs(primary.coordinateU), std::abs(primary.coordinateV));
    if (primaryEdgeMargin >= blendMargin) {
        candidatesOut[0U] = CrossFaceBlendCandidate{
            .faceIndex = primary.faceIndex,
            .tileX = quantizeTileIndex(primary.coordinateU),
            .tileY = quantizeTileIndex(primary.coordinateV),
            .coordinateU = primary.coordinateU,
            .coordinateV = primary.coordinateV,
            .normalizedWeight = 1.0,
        };
        return 1U;
    }

    const std::array<std::uint8_t, 3U> octantFaces{
        unitDirection.coordinateX >= 0.0 ? std::uint8_t{0U} : std::uint8_t{1U},
        unitDirection.coordinateY >= 0.0 ? std::uint8_t{2U} : std::uint8_t{3U},
        unitDirection.coordinateZ >= 0.0 ? std::uint8_t{4U} : std::uint8_t{5U},
    };
    std::uint32_t count = 0U;
    double weightSum = 0.0;
    for (const std::uint8_t candidateFace : octantFaces) {
        double coordinateU = 0.0;
        double coordinateV = 0.0;
        if (!projectUnitDirectionToFaceExtended(candidateFace, unitDirection, coordinateU, coordinateV)) {
            continue;
        }
        const double maximumAbsolute = std::max(std::abs(coordinateU), std::abs(coordinateV));
        if (maximumAbsolute >= 1.0 + blendMargin) {
            continue;
        }
        const double fraction = (1.0 + blendMargin - maximumAbsolute) / (2.0 * blendMargin);
        const double weight = smoothstepZeroOne(fraction);
        if (!(weight > 0.0)) {
            continue;
        }
        candidatesOut[count++] = CrossFaceBlendCandidate{
            .faceIndex = candidateFace,
            .tileX = quantizeTileIndex(std::clamp(coordinateU, -1.0, 1.0)),
            .tileY = quantizeTileIndex(std::clamp(coordinateV, -1.0, 1.0)),
            .coordinateU = coordinateU,
            .coordinateV = coordinateV,
            .normalizedWeight = weight,
        };
        weightSum += weight;
    }
    if (count == 0U || !(weightSum > 0.0)) {
        candidatesOut[0U] = CrossFaceBlendCandidate{
            .faceIndex = primary.faceIndex,
            .tileX = quantizeTileIndex(primary.coordinateU),
            .tileY = quantizeTileIndex(primary.coordinateV),
            .coordinateU = primary.coordinateU,
            .coordinateV = primary.coordinateV,
            .normalizedWeight = 1.0,
        };
        return 1U;
    }
    const double inverseWeightSum = 1.0 / weightSum;
    for (std::uint32_t index = 0U; index < count; ++index) {
        candidatesOut[index].normalizedWeight *= inverseWeightSum;
    }
    return count;
}

} // namespace derivean::engine::regionalCrustCascade
