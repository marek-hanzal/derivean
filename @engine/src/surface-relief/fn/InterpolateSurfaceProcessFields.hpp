#pragma once

#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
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

[[nodiscard]] inline SurfaceProcessPointSample gatherSurfaceProcessCornerSample(
    const SurfaceProcessReliefFields& processFields, std::span<const float> cellPlasticDamages,
    std::uint32_t cellIndex) noexcept {
    const float gradientEast =
        readSafeProcessVectorValue(processFields.deformation.topographicGradientEast, cellIndex, 0.0f);
    const float gradientNorth =
        readSafeProcessVectorValue(processFields.deformation.topographicGradientNorth, cellIndex, 0.0f);
    return SurfaceProcessPointSample{
        .felsicSilicateFraction = std::clamp(
            readSafeProcessVectorValue(processFields.deformation.felsicSilicateFraction, cellIndex, 0.0f), 0.0f, 1.0f),
        .surfaceIronMassFraction = std::clamp(
            readSafeProcessVectorValue(processFields.cellSurfaceIronMassFraction, cellIndex, 0.0f), 0.0f, 1.0f),
        .brittleDamage = std::clamp(readSafeProcessVectorValue(cellPlasticDamages, cellIndex, 0.0f), 0.0f, 1.0f),
        .maximumIncidentEdgeDamage =
            std::clamp(readSafeProcessVectorValue(processFields.deformation.maximumIncidentEdgeDamage, cellIndex, 0.0f),
                       0.0f, 1.0f),
        .signedConvergencePerSecond =
            readSafeProcessVectorValue(processFields.deformation.signedConvergencePerSecond, cellIndex, 0.0f),
        .macroSlopeMagnitude = std::hypot(gradientEast, gradientNorth),
        .grossPrecipitationMetersPerSecond =
            std::max(0.0f, readSafeProcessVectorValue(processFields.drainage.grossPrecipitationMetersPerSecond,
                                                      cellIndex, 0.0f)),
        .budykoAridityIndex = std::clamp(
            readSafeProcessVectorValue(processFields.drainage.budykoAridityIndex, cellIndex, 100.0f), 0.0f, 100.0f),
        .runoffDischargeCubicMetersPerSecond =
            std::max(0.0f, readSafeProcessVectorValue(processFields.drainage.runoffDischargeCubicMetersPerSecond,
                                                      cellIndex, 0.0f)),
        .closedBasinEvaporiteIndex = std::clamp(
            readSafeProcessVectorValue(processFields.drainage.closedBasinEvaporiteIndex, cellIndex, 0.0f), 0.0f, 1.0f),
        .equilibriumSnowIceFraction = std::clamp(
            readSafeProcessVectorValue(processFields.drainage.equilibriumSnowIceFraction, cellIndex, 0.0f), 0.0f, 1.0f),
        .equilibriumGlacierFraction = std::clamp(
            readSafeProcessVectorValue(processFields.drainage.equilibriumGlacierFraction, cellIndex, 0.0f), 0.0f, 1.0f),
        .sandAccumulationPotential = std::clamp(
            readSafeProcessVectorValue(processFields.aeolian.sandAccumulationPotential, cellIndex, 0.0f), 0.0f, 1.0f),
        .deflationLagPotential = std::clamp(
            readSafeProcessVectorValue(processFields.aeolian.deflationLagPotential, cellIndex, 0.0f), 0.0f, 1.0f),
        .windSpeedTenMetersPerSecond = std::max(
            0.0f, readSafeProcessVectorValue(processFields.surfaceWind.windSpeedTenMetersPerSecond, cellIndex, 0.0f)),
    };
}

[[nodiscard]] inline SurfaceProcessPointSample interpolateSurfaceProcessCornerSamples(
    const std::array<SurfaceProcessPointSample, 3U>& corners,
    const std::array<double, 3U>& barycentricWeights) noexcept {
    const float weightZero = static_cast<float>(barycentricWeights[0U]);
    const float weightOne = static_cast<float>(barycentricWeights[1U]);
    const float weightTwo = static_cast<float>(barycentricWeights[2U]);
    const auto blendField = [&](auto memberPointer) noexcept -> float {
        return weightZero * (corners[0U].*memberPointer) + weightOne * (corners[1U].*memberPointer) +
               weightTwo * (corners[2U].*memberPointer);
    };
    return SurfaceProcessPointSample{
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
    };
}

[[nodiscard]] inline SurfaceProcessPointSample interpolateSurfaceProcessPoint(
    const SurfaceProcessReliefFields& processFields, std::span<const float> cellPlasticDamages,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights) noexcept {
    const std::array<SurfaceProcessPointSample, 3U> corners{{
        gatherSurfaceProcessCornerSample(processFields, cellPlasticDamages, vertexCellIndices[0U]),
        gatherSurfaceProcessCornerSample(processFields, cellPlasticDamages, vertexCellIndices[1U]),
        gatherSurfaceProcessCornerSample(processFields, cellPlasticDamages, vertexCellIndices[2U]),
    }};
    return interpolateSurfaceProcessCornerSamples(corners, barycentricWeights);
}

} // namespace derivean::engine::surfaceExplorer
