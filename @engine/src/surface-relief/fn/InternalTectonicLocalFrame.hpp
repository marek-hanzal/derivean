#pragma once

#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer::detail {

struct TectonicLocalFrame {
    SphericalTangentVector worldPoint{};
    SphericalTangentVector strikeAxis{};
    SphericalTangentVector polarityVector{};
    SphericalTangentVector macroSlopeDirection{};
    double effectiveCoherence = 1.0;
    glm::dvec2 effectiveCoherenceGradient{0.0, 0.0};
    std::uint64_t seed = tectonicDefaultSeedSalt;
};

[[nodiscard]] inline TectonicLocalFrame buildTectonicLocalFrame(const TectonicLandformQuery& query,
                                                                double macroGradientSquared) noexcept {
    const double radiusMeters = std::max(query.planetRadiusMeters, tectonicMinimumPlanetRadiusMeters);
    const SphericalTangentFrame tangentFrame = buildSharedSphericalTangentFrame(query.unitDirection, radiusMeters);
    const SphericalTangentVector worldPoint{tangentFrame.normalUnit * radiusMeters, tangentFrame.eastUnit,
                                            tangentFrame.northUnit};
    const glm::dvec2 rawStrike{query.principalStrikeEast, query.principalStrikeNorth};
    const double strikeSquared = glm::dot(rawStrike, rawStrike);
    const glm::dvec2 strike = std::isfinite(strikeSquared) && strikeSquared > 1.0e-18
                                  ? rawStrike * (1.0 / std::sqrt(strikeSquared))
                                  : glm::dvec2{1.0, 0.0};
    const double rawCoherence =
        std::isfinite(query.principalStrikeCoherence) ? clampTectonicUnit(query.principalStrikeCoherence) : 1.0;
    const double coherenceFraction = clampTectonicUnit((rawCoherence - tectonicStrikeCoherenceBounds.lowerBound) *
                                                       tectonicStrikeCoherenceBounds.inverseSpan);
    const double coherenceGate = coherenceFraction * coherenceFraction * coherenceFraction *
                                 (coherenceFraction * (coherenceFraction * 6.0 - 15.0) + 10.0);
    const double effectiveCoherence = coherenceGate * tangentFrame.polarDirectionGate;
    const glm::dvec2 effectiveCoherenceGradient{0.0, coherenceGate * tangentFrame.polarDirectionGateNorthSlope};
    const double polarity =
        std::isfinite(query.scarpPolarityCrossStrike) ? std::clamp(query.scarpPolarityCrossStrike, -1.0, 1.0) : 0.0;
    const SphericalTangentVector crossStrikeBase = tangentFrame.tangentVector(strike.y, -strike.x);
    const double polarityScale = polarity * effectiveCoherence;
    const glm::dvec2 polarityScaleGradient = polarity * effectiveCoherenceGradient;
    const SphericalTangentVector polarityVector{
        polarityScale * crossStrikeBase.value,
        polarityScale * crossStrikeBase.eastDerivative + polarityScaleGradient.x * crossStrikeBase.value,
        polarityScale * crossStrikeBase.northDerivative + polarityScaleGradient.y * crossStrikeBase.value};
    const double inverseRegularizedMacro =
        1.0 / std::sqrt(macroGradientSquared + tectonicMacroSlopeRegularizationSquared);
    const double safeGradientEast = std::isfinite(query.topographicGradientEast) ? query.topographicGradientEast : 0.0;
    const double safeGradientNorth =
        std::isfinite(query.topographicGradientNorth) ? query.topographicGradientNorth : 0.0;
    return {worldPoint,
            tangentFrame.tangentVector(strike.x, strike.y),
            polarityVector,
            tangentFrame.polarGatedTangentVector(safeGradientEast * inverseRegularizedMacro,
                                                 safeGradientNorth * inverseRegularizedMacro),
            effectiveCoherence,
            effectiveCoherenceGradient,
            query.planetSeed != 0U ? query.planetSeed : tectonicDefaultSeedSalt};
}

} // namespace derivean::engine::surfaceExplorer::detail
