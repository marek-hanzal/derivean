#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct NematicStrikeInterpolationResult {
    glm::dvec2 strikeEastNorth{1.0, 0.0};
    double coherence = 1.0;
};

// Interpolates three Delaunay-corner tangent strike directions nematically using the double-angle orientation tensor
// (cos 2*theta, sin 2*theta) weighted by per-corner anisotropy coherence, returning both unit strike and coherence
// S in [0, 1] (Bigun & Granlund 1987). Isotropic corners (coherence == 0) contribute zero orientation bias.
[[nodiscard]] inline NematicStrikeInterpolationResult interpolateNematicStrikeWithCoherence(
    const std::array<glm::dvec2, 3U>& cornerStrikeEastNorth, const std::array<double, 3U>& barycentricWeights,
    const std::array<double, 3U>& cornerCoherences) noexcept {
    double cosineSum = 0.0;
    double sineSum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double rawCoherence = cornerCoherences[corner];
        const double cornerCoherence = std::isfinite(rawCoherence) ? std::clamp(rawCoherence, 0.0, 1.0) : 0.0;
        const double weight = std::max(0.0, barycentricWeights[corner]) * cornerCoherence;
        const glm::dvec2 strike = cornerStrikeEastNorth[corner];
        const double lengthSquared = glm::dot(strike, strike);
        if (weight > 0.0 && std::isfinite(lengthSquared) && lengthSquared > 1.0e-24) {
            const double scale = weight / lengthSquared;
            cosineSum += scale * (strike.x * strike.x - strike.y * strike.y);
            sineSum += scale * (2.0 * strike.x * strike.y);
        }
    }
    const double tensorSquared = cosineSum * cosineSum + sineSum * sineSum;
    if (!std::isfinite(tensorSquared) || !(tensorSquared > 1.0e-24)) {
        return {{1.0, 0.0}, 0.0};
    }
    const double tensorMagnitude = std::sqrt(tensorSquared);
    const double inverseTensor = 1.0 / tensorMagnitude;
    const double cosineDouble = cosineSum * inverseTensor;
    const double sineDouble = sineSum * inverseTensor;
    const double coherence = std::clamp(tensorMagnitude, 0.0, 1.0);
    if (cosineDouble >= 0.0) {
        const double cosineHalf = std::sqrt(std::max(0.5 * (1.0 + cosineDouble), 0.0));
        return {{cosineHalf, (0.5 * sineDouble) / cosineHalf}, coherence};
    }
    const double sineHalfMagnitude = std::sqrt(std::max(0.5 * (1.0 - cosineDouble), 0.0));
    const double sineHalf = sineDouble < 0.0 ? -sineHalfMagnitude : sineHalfMagnitude;
    return {{(0.5 * sineDouble) / sineHalf, sineHalf}, coherence};
}

[[nodiscard]] inline NematicStrikeInterpolationResult interpolateNematicStrikeWithCoherence(
    const std::array<glm::dvec2, 3U>& cornerStrikeEastNorth,
    const std::array<double, 3U>& barycentricWeights) noexcept {
    return interpolateNematicStrikeWithCoherence(cornerStrikeEastNorth, barycentricWeights, {1.0, 1.0, 1.0});
}

[[nodiscard]] inline glm::dvec2 interpolateNematicStrikeDirection(
    const std::array<glm::dvec2, 3U>& cornerStrikeEastNorth,
    const std::array<double, 3U>& barycentricWeights) noexcept {
    return interpolateNematicStrikeWithCoherence(cornerStrikeEastNorth, barycentricWeights).strikeEastNorth;
}

// Interpolates signed cross-strike scarp polarity by blending the 180-degree-invariant asymmetry vector
// polarity * (strikeNorth, -strikeEast) and projecting onto the resolved nematic cross-strike normal.
[[nodiscard]] inline double interpolateSignInvariantScarpPolarity(
    const std::array<glm::dvec2, 3U>& cornerStrikeEastNorth, const std::array<double, 3U>& cornerScarpPolarities,
    const std::array<double, 3U>& barycentricWeights, glm::dvec2 resolvedStrikeEastNorth) noexcept {
    if (cornerScarpPolarities[0U] == 0.0 && cornerScarpPolarities[1U] == 0.0 && cornerScarpPolarities[2U] == 0.0) {
        return 0.0;
    }
    double asymmetryEast = 0.0;
    double asymmetryNorth = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = std::max(0.0, barycentricWeights[corner]);
        const double polarity = cornerScarpPolarities[corner];
        if (!(weight > 0.0) || polarity == 0.0 || !std::isfinite(polarity)) {
            continue;
        }
        const glm::dvec2 strike = cornerStrikeEastNorth[corner];
        const double lengthSquared = glm::dot(strike, strike);
        if (std::isfinite(lengthSquared) && lengthSquared > 1.0e-24) {
            const double scale = (weight * std::clamp(polarity, -1.0, 1.0)) / std::sqrt(lengthSquared);
            asymmetryEast += scale * strike.y;
            asymmetryNorth -= scale * strike.x;
        }
    }
    const double strikeSquared = glm::dot(resolvedStrikeEastNorth, resolvedStrikeEastNorth);
    if (!std::isfinite(strikeSquared) || !(strikeSquared > 1.0e-24)) {
        return 0.0;
    }
    const double projected = (asymmetryEast * resolvedStrikeEastNorth.y - asymmetryNorth * resolvedStrikeEastNorth.x) /
                             std::sqrt(strikeSquared);
    return std::isfinite(projected) ? std::clamp(projected, -1.0, 1.0) : 0.0;
}

} // namespace derivean::engine::surfaceExplorer
