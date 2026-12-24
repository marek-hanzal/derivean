#pragma once

#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline float readSafeProcessVectorValue(std::span<const float> values, std::uint32_t cellIndex,
                                                      float fallbackValue = 0.0f) noexcept {
    if (cellIndex >= values.size()) {
        return fallbackValue;
    }
    const float value = values[cellIndex];
    return std::isfinite(value) ? value : fallbackValue;
}

// Interpolates three Delaunay-corner tangent strike directions nematically using the double-angle orientation tensor
// (cos 2*theta, sin 2*theta) so 180-degree strike sign flips across symmetric ridge crests produce zero discontinuities
// (Bigun & Granlund 1987; docs/credits.md).
[[nodiscard]] inline glm::dvec2 interpolateNematicStrikeDirection(
    const std::array<glm::dvec2, 3U>& cornerStrikeEastNorth,
    const std::array<double, 3U>& barycentricWeights) noexcept {
    double cosineSum = 0.0;
    double sineSum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = std::max(0.0, barycentricWeights[corner]);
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
        return {1.0, 0.0};
    }
    const double inverseTensor = 1.0 / std::sqrt(tensorSquared);
    const double cosineDouble = cosineSum * inverseTensor;
    const double sineDouble = sineSum * inverseTensor;
    if (cosineDouble >= 0.0) {
        const double cosineHalf = std::sqrt(std::max(0.5 * (1.0 + cosineDouble), 0.0));
        return {cosineHalf, (0.5 * sineDouble) / cosineHalf};
    }
    const double sineHalfMagnitude = std::sqrt(std::max(0.5 * (1.0 - cosineDouble), 0.0));
    const double sineHalf = sineDouble < 0.0 ? -sineHalfMagnitude : sineHalfMagnitude;
    return {(0.5 * sineDouble) / sineHalf, sineHalf};
}

// Interpolates signed cross-strike scarp polarity across three Delaunay corners by blending the 180-degree-invariant
// asymmetry vector polarity * (strikeNorth, -strikeEast) and projecting onto the resolved nematic cross-strike normal.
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

[[nodiscard]] inline SurfaceProcessPointSample gatherSurfaceProcessCornerSample(
    const SurfaceProcessReliefFields& processFields, std::span<const float> cellPlasticDamages,
    std::uint32_t cellIndex) noexcept {
    const auto& deformation = processFields.deformation;
    const auto& drainage = processFields.drainage;
    const auto& surfaceWind = processFields.surfaceWind;
    const auto& aeolian = processFields.aeolian;
    const float gradientEast = readSafeProcessVectorValue(deformation.topographicGradientEast, cellIndex, 0.0f);
    const float gradientNorth = readSafeProcessVectorValue(deformation.topographicGradientNorth, cellIndex, 0.0f);
    return SurfaceProcessPointSample{
        .felsicSilicateFraction =
            std::clamp(readSafeProcessVectorValue(deformation.felsicSilicateFraction, cellIndex, 0.0f), 0.0f, 1.0f),
        .surfaceIronMassFraction = std::clamp(
            readSafeProcessVectorValue(processFields.cellSurfaceIronMassFraction, cellIndex, 0.0f), 0.0f, 1.0f),
        .brittleDamage = std::clamp(readSafeProcessVectorValue(cellPlasticDamages, cellIndex, 0.0f), 0.0f, 1.0f),
        .maximumIncidentEdgeDamage =
            std::clamp(readSafeProcessVectorValue(deformation.maximumIncidentEdgeDamage, cellIndex, 0.0f), 0.0f, 1.0f),
        .signedConvergencePerSecond =
            readSafeProcessVectorValue(deformation.signedConvergencePerSecond, cellIndex, 0.0f),
        .macroSlopeMagnitude = std::hypot(gradientEast, gradientNorth),
        .grossPrecipitationMetersPerSecond =
            std::max(0.0f, readSafeProcessVectorValue(drainage.grossPrecipitationMetersPerSecond, cellIndex, 0.0f)),
        .budykoAridityIndex =
            std::clamp(readSafeProcessVectorValue(drainage.budykoAridityIndex, cellIndex, 100.0f), 0.0f, 100.0f),
        .runoffDischargeCubicMetersPerSecond =
            std::max(0.0f, readSafeProcessVectorValue(drainage.runoffDischargeCubicMetersPerSecond, cellIndex, 0.0f)),
        .closedBasinEvaporiteIndex =
            std::clamp(readSafeProcessVectorValue(drainage.closedBasinEvaporiteIndex, cellIndex, 0.0f), 0.0f, 1.0f),
        .equilibriumSnowIceFraction =
            std::clamp(readSafeProcessVectorValue(drainage.equilibriumSnowIceFraction, cellIndex, 0.0f), 0.0f, 1.0f),
        .equilibriumGlacierFraction =
            std::clamp(readSafeProcessVectorValue(drainage.equilibriumGlacierFraction, cellIndex, 0.0f), 0.0f, 1.0f),
        .sandAccumulationPotential =
            std::clamp(readSafeProcessVectorValue(aeolian.sandAccumulationPotential, cellIndex, 0.0f), 0.0f, 1.0f),
        .deflationLagPotential =
            std::clamp(readSafeProcessVectorValue(aeolian.deflationLagPotential, cellIndex, 0.0f), 0.0f, 1.0f),
        .windSpeedTenMetersPerSecond =
            std::max(0.0f, readSafeProcessVectorValue(surfaceWind.windSpeedTenMetersPerSecond, cellIndex, 0.0f)),
        .crustalThicknessMeters =
            std::max(0.0f, readSafeProcessVectorValue(deformation.crustalThicknessMeters, cellIndex, 7'000.0f)),
        .deviatoricShearRatePerSecond =
            std::max(0.0f, readSafeProcessVectorValue(deformation.deviatoricShearRatePerSecond, cellIndex, 0.0f)),
        .principalStrikeEast = readSafeProcessVectorValue(deformation.principalStrikeEast, cellIndex, 1.0f),
        .principalStrikeNorth = readSafeProcessVectorValue(deformation.principalStrikeNorth, cellIndex, 0.0f),
        .scarpPolarityCrossStrike =
            std::clamp(readSafeProcessVectorValue(deformation.scarpPolarityCrossStrike, cellIndex, 0.0f), -1.0f, 1.0f),
        .topographicGradientEast = gradientEast,
        .topographicGradientNorth = gradientNorth,
        .downhillFlowEast = readSafeProcessVectorValue(drainage.downhillFlowEast, cellIndex, 0.0f),
        .downhillFlowNorth = readSafeProcessVectorValue(drainage.downhillFlowNorth, cellIndex, 0.0f),
        .windEastMetersPerSecond = readSafeProcessVectorValue(surfaceWind.windEastMetersPerSecond, cellIndex, 0.0f),
        .windNorthMetersPerSecond = readSafeProcessVectorValue(surfaceWind.windNorthMetersPerSecond, cellIndex, 0.0f),
        .aerodynamicDragLengthMeters =
            std::max(0.0f, readSafeProcessVectorValue(aeolian.aerodynamicDragLengthMeters, cellIndex, 0.5f)),
    };
}

[[nodiscard]] inline SurfaceProcessPointSample interpolateSurfaceProcessCornerSamples(
    const std::array<SurfaceProcessPointSample, 3U>& corners, const std::array<double, 3U>& barycentricWeights,
    bool interpolateNematicStrike = true) noexcept {
    const float weightZero = static_cast<float>(barycentricWeights[0U]);
    const float weightOne = static_cast<float>(barycentricWeights[1U]);
    const float weightTwo = static_cast<float>(barycentricWeights[2U]);
    const auto blendField = [&](auto memberPointer) noexcept -> float {
        return weightZero * (corners[0U].*memberPointer) + weightOne * (corners[1U].*memberPointer) +
               weightTwo * (corners[2U].*memberPointer);
    };
    SurfaceProcessPointSample interpolated{
        .felsicSilicateFraction = blendField(&SurfaceProcessPointSample::felsicSilicateFraction),
        .surfaceIronMassFraction = blendField(&SurfaceProcessPointSample::surfaceIronMassFraction),
        .brittleDamage = blendField(&SurfaceProcessPointSample::brittleDamage),
        .maximumIncidentEdgeDamage = blendField(&SurfaceProcessPointSample::maximumIncidentEdgeDamage),
        .signedConvergencePerSecond = blendField(&SurfaceProcessPointSample::signedConvergencePerSecond),
        .macroSlopeMagnitude = blendField(&SurfaceProcessPointSample::macroSlopeMagnitude),
        .grossPrecipitationMetersPerSecond = blendField(&SurfaceProcessPointSample::grossPrecipitationMetersPerSecond),
        .budykoAridityIndex = blendField(&SurfaceProcessPointSample::budykoAridityIndex),
        .runoffDischargeCubicMetersPerSecond =
            blendField(&SurfaceProcessPointSample::runoffDischargeCubicMetersPerSecond),
        .closedBasinEvaporiteIndex = blendField(&SurfaceProcessPointSample::closedBasinEvaporiteIndex),
        .equilibriumSnowIceFraction = blendField(&SurfaceProcessPointSample::equilibriumSnowIceFraction),
        .equilibriumGlacierFraction = blendField(&SurfaceProcessPointSample::equilibriumGlacierFraction),
        .sandAccumulationPotential = blendField(&SurfaceProcessPointSample::sandAccumulationPotential),
        .deflationLagPotential = blendField(&SurfaceProcessPointSample::deflationLagPotential),
        .windSpeedTenMetersPerSecond = blendField(&SurfaceProcessPointSample::windSpeedTenMetersPerSecond),
        .crustalThicknessMeters = blendField(&SurfaceProcessPointSample::crustalThicknessMeters),
        .deviatoricShearRatePerSecond = blendField(&SurfaceProcessPointSample::deviatoricShearRatePerSecond),
        .topographicGradientEast = blendField(&SurfaceProcessPointSample::topographicGradientEast),
        .topographicGradientNorth = blendField(&SurfaceProcessPointSample::topographicGradientNorth),
        .downhillFlowEast = blendField(&SurfaceProcessPointSample::downhillFlowEast),
        .downhillFlowNorth = blendField(&SurfaceProcessPointSample::downhillFlowNorth),
        .windEastMetersPerSecond = blendField(&SurfaceProcessPointSample::windEastMetersPerSecond),
        .windNorthMetersPerSecond = blendField(&SurfaceProcessPointSample::windNorthMetersPerSecond),
        .aerodynamicDragLengthMeters = blendField(&SurfaceProcessPointSample::aerodynamicDragLengthMeters),
    };
    if (interpolateNematicStrike) {
        const std::array<glm::dvec2, 3U> cornerStrikes{{
            {static_cast<double>(corners[0U].principalStrikeEast),
             static_cast<double>(corners[0U].principalStrikeNorth)},
            {static_cast<double>(corners[1U].principalStrikeEast),
             static_cast<double>(corners[1U].principalStrikeNorth)},
            {static_cast<double>(corners[2U].principalStrikeEast),
             static_cast<double>(corners[2U].principalStrikeNorth)},
        }};
        const std::array<double, 3U> cornerPolarities{
            static_cast<double>(corners[0U].scarpPolarityCrossStrike),
            static_cast<double>(corners[1U].scarpPolarityCrossStrike),
            static_cast<double>(corners[2U].scarpPolarityCrossStrike),
        };
        const glm::dvec2 resolvedStrike = interpolateNematicStrikeDirection(cornerStrikes, barycentricWeights);
        interpolated.principalStrikeEast = static_cast<float>(resolvedStrike.x);
        interpolated.principalStrikeNorth = static_cast<float>(resolvedStrike.y);
        interpolated.scarpPolarityCrossStrike = static_cast<float>(
            interpolateSignInvariantScarpPolarity(cornerStrikes, cornerPolarities, barycentricWeights, resolvedStrike));
    }
    return interpolated;
}

[[nodiscard]] inline SurfaceProcessPointSample interpolateSurfaceProcessPoint(
    const SurfaceProcessReliefFields& processFields, std::span<const float> cellPlasticDamages,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    bool interpolateNematicStrike = true) noexcept {
    const std::array<SurfaceProcessPointSample, 3U> corners{{
        gatherSurfaceProcessCornerSample(processFields, cellPlasticDamages, vertexCellIndices[0U]),
        gatherSurfaceProcessCornerSample(processFields, cellPlasticDamages, vertexCellIndices[1U]),
        gatherSurfaceProcessCornerSample(processFields, cellPlasticDamages, vertexCellIndices[2U]),
    }};
    return interpolateSurfaceProcessCornerSamples(corners, barycentricWeights, interpolateNematicStrike);
}

} // namespace derivean::engine::surfaceExplorer
