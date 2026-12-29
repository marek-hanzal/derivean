#pragma once

#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline float computeSaturatedAnisotropy(float magnitude, float referenceScale) noexcept {
    const float ratio = magnitude / referenceScale;
    const float ratioSquared = ratio * ratio;
    return ratioSquared / (1.0f + ratioSquared);
}

[[nodiscard]] inline DirectColumnTriangleCache::ProcessCornerScalars gatherDirectProcessCornerScalars(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary, std::uint32_t cellIndex, bool includeFallbackLithology,
    bool hasDirection) noexcept {
    const auto& processFields = planetary.processFields;
    const auto& deformation = processFields.deformation;
    const auto& drainage = processFields.drainage;
    const auto readFloat = [&](std::span<const float> values, float fallbackValue) noexcept -> float {
        return surfaceExplorer::readSafeProcessVectorValue(values, cellIndex, fallbackValue);
    };
    const auto readNonNegative = [&](std::span<const float> values, float fallbackValue = 0.0f) noexcept -> float {
        return std::max(0.0f, readFloat(values, fallbackValue));
    };
    const auto readUnit = [&](std::span<const float> values) noexcept -> float {
        return std::clamp(readFloat(values, 0.0f), 0.0f, 1.0f);
    };

    const float gradientEast = readFloat(deformation.topographicGradientEast, 0.0f);
    const float gradientNorth = readFloat(deformation.topographicGradientNorth, 0.0f);
    const float signedConvergencePerSecond = readFloat(deformation.signedConvergencePerSecond, 0.0f);
    const float macroSlopeMagnitude = std::hypot(gradientEast, gradientNorth);
    const float topographicReliefSlope = readNonNegative(processFields.cellTopographicReliefSlope);
    const float deviatoricShearRatePerSecond = readNonNegative(deformation.deviatoricShearRatePerSecond);
    const float scarpPolarityCrossStrike =
        std::clamp(readFloat(deformation.scarpPolarityCrossStrike, 0.0f), -1.0f, 1.0f);
    const bool hasStrikeVector =
        cellIndex < deformation.principalStrikeEast.size() && cellIndex < deformation.principalStrikeNorth.size();
    const float principalStrikeEast = hasStrikeVector ? readFloat(deformation.principalStrikeEast, 0.0f) : 0.0f;
    const float principalStrikeNorth = hasStrikeVector ? readFloat(deformation.principalStrikeNorth, 0.0f) : 0.0f;
    const float principalStrikeLength = std::hypot(principalStrikeEast, principalStrikeNorth);

    const float strainAnisotropy = computeSaturatedAnisotropy(
        std::max(deviatoricShearRatePerSecond, std::abs(signedConvergencePerSecond)), 2.5e-17f);
    const float slopeAnisotropy =
        computeSaturatedAnisotropy(std::max(macroSlopeMagnitude, topographicReliefSlope), 1.5e-3f);
    const float polarityAnisotropy = std::clamp(std::abs(scarpPolarityCrossStrike) / 0.15f, 0.0f, 1.0f);
    const float principalStrikeCoherence =
        principalStrikeLength > 1.0e-6f
            ? std::clamp(std::max({strainAnisotropy, slopeAnisotropy, polarityAnisotropy}), 0.0f, 1.0f)
            : 0.0f;

    DirectColumnTriangleCache::ProcessCornerScalars corner{};
    corner.budykoAridityIndex = std::clamp(readFloat(drainage.budykoAridityIndex, 100.0f), 0.0f, 100.0f);
    corner.runoffDischargeCubicMetersPerSecond = readNonNegative(drainage.runoffDischargeCubicMetersPerSecond);
    corner.signedConvergencePerSecond = signedConvergencePerSecond;
    corner.principalStrikeEast = principalStrikeEast;
    corner.principalStrikeNorth = principalStrikeNorth;
    corner.principalStrikeCoherence = principalStrikeCoherence;
    corner.surfaceWindEastMetersPerSecond = readFloat(processFields.surfaceWind.windEastMetersPerSecond, 0.0f);
    corner.surfaceWindNorthMetersPerSecond = readFloat(processFields.surfaceWind.windNorthMetersPerSecond, 0.0f);

    if (hasDirection) {
        const core::Vector3Double& rawDirection = planetary.grid->cellDirections[cellIndex];
        corner.cornerNormalUnit =
            glm::normalize(glm::dvec3{rawDirection.coordinateX, rawDirection.coordinateY, rawDirection.coordinateZ});
        glm::dvec3 cornerEast{};
        glm::dvec3 cornerNorth{};
        surfaceExplorer::detail::computeSphericalEastNorthAxes(corner.cornerNormalUnit, cornerEast, cornerNorth);
        corner.principalStrikeWorldVector = static_cast<double>(principalStrikeEast) * cornerEast +
                                            static_cast<double>(principalStrikeNorth) * cornerNorth;
    }

    if (includeFallbackLithology) {
        corner.crustalThicknessMeters = readNonNegative(deformation.crustalThicknessMeters, 7'000.0f);
        corner.soilThicknessMeters = readNonNegative(processFields.cellSoilThicknessMeters);
        corner.deviatoricShearRatePerSecond = deviatoricShearRatePerSecond;
        corner.coarseSiliciclasticThicknessMeters =
            readNonNegative(processFields.cellCoarseSiliciclasticThicknessMeters);
        corner.fineSiliciclasticThicknessMeters = readNonNegative(processFields.cellFineSiliciclasticThicknessMeters);
        corner.carbonateThicknessMeters = readNonNegative(processFields.cellCarbonateThicknessMeters);
        corner.biogenicCarbonateThicknessMeters = readNonNegative(processFields.cellBiogenicCarbonateThicknessMeters);
        corner.evaporiteThicknessMeters = readNonNegative(processFields.cellEvaporiteThicknessMeters);
        corner.sedimentLithificationFraction = readUnit(processFields.cellSedimentLithificationFraction);
        corner.glacialErosionDepthMeters = readNonNegative(processFields.cellGlacialErosionDepthMeters);
        corner.vegetationBiomassKilogramsPerSquareMeter =
            readNonNegative(processFields.cellVegetationBiomassKilogramsPerSquareMeter);
        corner.maficVolcanicEdificeThicknessMeters =
            readNonNegative(processFields.cellMaficVolcanicEdificeThicknessMeters);
        corner.felsicVolcanicEdificeThicknessMeters =
            readNonNegative(processFields.cellFelsicVolcanicEdificeThicknessMeters);
        corner.felsicSilicateFraction = readUnit(deformation.felsicSilicateFraction);
    }
    return corner;
}

} // namespace derivean::engine::terrainArchetypes::detail
