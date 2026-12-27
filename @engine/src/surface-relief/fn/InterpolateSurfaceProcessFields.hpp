// Cohesive triangle interpolation and corner gathering for SurfaceProcessReliefFields including intrinsic strike
// coherence derivation and 180-degree nematic orientation blending (267 lines).
#pragma once

#include "surface-relief/fn/InternalNematicOrientationInterpolation.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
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
    const auto& deformation = processFields.deformation;
    const auto& drainage = processFields.drainage;
    const auto& surfaceWind = processFields.surfaceWind;
    const auto& aeolian = processFields.aeolian;
    const float gradientEast = readSafeProcessVectorValue(deformation.topographicGradientEast, cellIndex, 0.0f);
    const float gradientNorth = readSafeProcessVectorValue(deformation.topographicGradientNorth, cellIndex, 0.0f);
    const auto unit = [&](std::span<const float> values) noexcept {
        return std::clamp(readSafeProcessVectorValue(values, cellIndex, 0.0f), 0.0f, 1.0f);
    };
    const auto nonNegative = [&](std::span<const float> values, float fallback = 0.0f) noexcept {
        return std::max(0.0f, readSafeProcessVectorValue(values, cellIndex, fallback));
    };
    const float signedConvergencePerSecond =
        readSafeProcessVectorValue(deformation.signedConvergencePerSecond, cellIndex, 0.0f);
    const float macroSlopeMagnitude = std::hypot(gradientEast, gradientNorth);
    const float topographicReliefSlope = nonNegative(processFields.cellTopographicReliefSlope);
    const float deviatoricShearRatePerSecond = nonNegative(deformation.deviatoricShearRatePerSecond);
    const float scarpPolarityCrossStrike =
        std::clamp(readSafeProcessVectorValue(deformation.scarpPolarityCrossStrike, cellIndex, 0.0f), -1.0f, 1.0f);
    const bool hasStrikeVector =
        cellIndex < deformation.principalStrikeEast.size() && cellIndex < deformation.principalStrikeNorth.size();
    const float principalStrikeEast =
        hasStrikeVector ? readSafeProcessVectorValue(deformation.principalStrikeEast, cellIndex, 0.0f) : 0.0f;
    const float principalStrikeNorth =
        hasStrikeVector ? readSafeProcessVectorValue(deformation.principalStrikeNorth, cellIndex, 0.0f) : 0.0f;
    const float principalStrikeLength = std::hypot(principalStrikeEast, principalStrikeNorth);
    // Derive per-cell anisotropy coherence directly from tectonic strain, topographic slope, and cross-strike
    // asymmetry so isotropic flat cells (where @simulation falls back to (1, 0)) report exact 0.0 coherence instead
    // of injecting spurious East-West structural strike grooves.
    const float strainRateMagnitude = std::max(deviatoricShearRatePerSecond, std::abs(signedConvergencePerSecond));
    const float normalizedStrain = strainRateMagnitude / 2.5e-17f;
    const float strainAnisotropy = (normalizedStrain * normalizedStrain) / (1.0f + normalizedStrain * normalizedStrain);
    const float normalizedSlope = std::max(macroSlopeMagnitude, topographicReliefSlope) / 1.5e-3f;
    const float slopeAnisotropy = (normalizedSlope * normalizedSlope) / (1.0f + normalizedSlope * normalizedSlope);
    const float polarityAnisotropy = std::clamp(std::abs(scarpPolarityCrossStrike) / 0.15f, 0.0f, 1.0f);
    const float principalStrikeCoherence =
        principalStrikeLength > 1.0e-6f
            ? std::clamp(std::max({strainAnisotropy, slopeAnisotropy, polarityAnisotropy}), 0.0f, 1.0f)
            : 0.0f;
    return SurfaceProcessPointSample{
        .felsicSilicateFraction = unit(deformation.felsicSilicateFraction),
        .surfaceIronMassFraction = unit(processFields.cellSurfaceIronMassFraction),
        .basaltFreshness = unit(processFields.cellBasaltFreshness),
        .coarseSiliciclasticThicknessMeters = nonNegative(processFields.cellCoarseSiliciclasticThicknessMeters),
        .fineSiliciclasticThicknessMeters = nonNegative(processFields.cellFineSiliciclasticThicknessMeters),
        .carbonateThicknessMeters = nonNegative(processFields.cellCarbonateThicknessMeters),
        .biogenicCarbonateThicknessMeters = nonNegative(processFields.cellBiogenicCarbonateThicknessMeters),
        .evaporiteThicknessMeters = nonNegative(processFields.cellEvaporiteThicknessMeters),
        .sedimentLithificationFraction = unit(processFields.cellSedimentLithificationFraction),
        .maficVolcanicEdificeThicknessMeters = nonNegative(processFields.cellMaficVolcanicEdificeThicknessMeters),
        .felsicVolcanicEdificeThicknessMeters = nonNegative(processFields.cellFelsicVolcanicEdificeThicknessMeters),
        .glacialErosionDepthMeters = nonNegative(processFields.cellGlacialErosionDepthMeters),
        .soilThicknessMeters = nonNegative(processFields.cellSoilThicknessMeters),
        .vegetationBiomassKilogramsPerSquareMeter =
            nonNegative(processFields.cellVegetationBiomassKilogramsPerSquareMeter),
        .brittleDamage = unit(cellPlasticDamages),
        .maximumIncidentEdgeDamage = unit(deformation.maximumIncidentEdgeDamage),
        .signedConvergencePerSecond = signedConvergencePerSecond,
        .macroSlopeMagnitude = macroSlopeMagnitude,
        .topographicReliefSlope = topographicReliefSlope,
        .topographicLaplacianPerMeter =
            readSafeProcessVectorValue(processFields.cellTopographicLaplacianPerMeter, cellIndex, 0.0f),
        .drainageAreaRatio =
            std::max(1.0f, readSafeProcessVectorValue(processFields.cellDrainageAreaRatio, cellIndex, 1.0f)),
        .grossPrecipitationMetersPerSecond = nonNegative(drainage.grossPrecipitationMetersPerSecond),
        .budykoAridityIndex =
            std::clamp(readSafeProcessVectorValue(drainage.budykoAridityIndex, cellIndex, 100.0f), 0.0f, 100.0f),
        .runoffDischargeCubicMetersPerSecond = nonNegative(drainage.runoffDischargeCubicMetersPerSecond),
        .closedBasinEvaporiteIndex = unit(drainage.closedBasinEvaporiteIndex),
        .equilibriumSnowIceFraction = unit(drainage.equilibriumSnowIceFraction),
        .equilibriumGlacierFraction = unit(drainage.equilibriumGlacierFraction),
        .sandAccumulationPotential = unit(aeolian.sandAccumulationPotential),
        .deflationLagPotential = unit(aeolian.deflationLagPotential),
        .windSpeedTenMetersPerSecond = nonNegative(surfaceWind.windSpeedTenMetersPerSecond),
        .crustalThicknessMeters = nonNegative(deformation.crustalThicknessMeters, 7'000.0f),
        .deviatoricShearRatePerSecond = deviatoricShearRatePerSecond,
        .principalStrikeEast = principalStrikeEast,
        .principalStrikeNorth = principalStrikeNorth,
        .principalStrikeCoherence = principalStrikeCoherence,
        .scarpPolarityCrossStrike = scarpPolarityCrossStrike,
        .topographicGradientEast = gradientEast,
        .topographicGradientNorth = gradientNorth,
        .downhillFlowEast = readSafeProcessVectorValue(drainage.downhillFlowEast, cellIndex, 0.0f),
        .downhillFlowNorth = readSafeProcessVectorValue(drainage.downhillFlowNorth, cellIndex, 0.0f),
        .windEastMetersPerSecond = readSafeProcessVectorValue(surfaceWind.windEastMetersPerSecond, cellIndex, 0.0f),
        .windNorthMetersPerSecond = readSafeProcessVectorValue(surfaceWind.windNorthMetersPerSecond, cellIndex, 0.0f),
        .aerodynamicDragLengthMeters = nonNegative(aeolian.aerodynamicDragLengthMeters, 0.5f),
        .oxygenPartialPressurePascals = std::max(0.0f, processFields.oxygenPartialPressurePascals),
    };
}

// Interpolates process scalars and tangent vector/nematic fields across a spherical Delaunay triangle. When corner
// normals and targetDirectionUnit are supplied, vector fields are summed in 3D and projected into the target tangent
// plane and strikes undergo exact Levi-Civita parallel transport across both poles.
[[nodiscard]] inline SurfaceProcessPointSample interpolateSurfaceProcessCornerSamples(
    const std::array<SurfaceProcessPointSample, 3U>& corners, const std::array<double, 3U>& barycentricWeights,
    bool interpolateNematicStrike = true, const std::array<glm::dvec3, 3U>* cornerDirections = nullptr,
    const glm::dvec3* targetDirectionUnit = nullptr) noexcept {
    const float weightZero = static_cast<float>(barycentricWeights[0U]);
    const float weightOne = static_cast<float>(barycentricWeights[1U]);
    const float weightTwo = static_cast<float>(barycentricWeights[2U]);
    const auto blend = [&](auto memberPointer) noexcept -> float {
        return weightZero * (corners[0U].*memberPointer) + weightOne * (corners[1U].*memberPointer) +
               weightTwo * (corners[2U].*memberPointer);
    };
    SurfaceProcessPointSample interpolated{
        .felsicSilicateFraction = blend(&SurfaceProcessPointSample::felsicSilicateFraction),
        .surfaceIronMassFraction = blend(&SurfaceProcessPointSample::surfaceIronMassFraction),
        .basaltFreshness = blend(&SurfaceProcessPointSample::basaltFreshness),
        .coarseSiliciclasticThicknessMeters = blend(&SurfaceProcessPointSample::coarseSiliciclasticThicknessMeters),
        .fineSiliciclasticThicknessMeters = blend(&SurfaceProcessPointSample::fineSiliciclasticThicknessMeters),
        .carbonateThicknessMeters = blend(&SurfaceProcessPointSample::carbonateThicknessMeters),
        .biogenicCarbonateThicknessMeters = blend(&SurfaceProcessPointSample::biogenicCarbonateThicknessMeters),
        .evaporiteThicknessMeters = blend(&SurfaceProcessPointSample::evaporiteThicknessMeters),
        .sedimentLithificationFraction = blend(&SurfaceProcessPointSample::sedimentLithificationFraction),
        .maficVolcanicEdificeThicknessMeters = blend(&SurfaceProcessPointSample::maficVolcanicEdificeThicknessMeters),
        .felsicVolcanicEdificeThicknessMeters = blend(&SurfaceProcessPointSample::felsicVolcanicEdificeThicknessMeters),
        .glacialErosionDepthMeters = blend(&SurfaceProcessPointSample::glacialErosionDepthMeters),
        .soilThicknessMeters = blend(&SurfaceProcessPointSample::soilThicknessMeters),
        .vegetationBiomassKilogramsPerSquareMeter =
            blend(&SurfaceProcessPointSample::vegetationBiomassKilogramsPerSquareMeter),
        .brittleDamage = blend(&SurfaceProcessPointSample::brittleDamage),
        .maximumIncidentEdgeDamage = blend(&SurfaceProcessPointSample::maximumIncidentEdgeDamage),
        .signedConvergencePerSecond = blend(&SurfaceProcessPointSample::signedConvergencePerSecond),
        .macroSlopeMagnitude = blend(&SurfaceProcessPointSample::macroSlopeMagnitude),
        .topographicReliefSlope = blend(&SurfaceProcessPointSample::topographicReliefSlope),
        .topographicLaplacianPerMeter = blend(&SurfaceProcessPointSample::topographicLaplacianPerMeter),
        .drainageAreaRatio = blend(&SurfaceProcessPointSample::drainageAreaRatio),
        .grossPrecipitationMetersPerSecond = blend(&SurfaceProcessPointSample::grossPrecipitationMetersPerSecond),
        .budykoAridityIndex = blend(&SurfaceProcessPointSample::budykoAridityIndex),
        .runoffDischargeCubicMetersPerSecond = blend(&SurfaceProcessPointSample::runoffDischargeCubicMetersPerSecond),
        .closedBasinEvaporiteIndex = blend(&SurfaceProcessPointSample::closedBasinEvaporiteIndex),
        .equilibriumSnowIceFraction = blend(&SurfaceProcessPointSample::equilibriumSnowIceFraction),
        .equilibriumGlacierFraction = blend(&SurfaceProcessPointSample::equilibriumGlacierFraction),
        .sandAccumulationPotential = blend(&SurfaceProcessPointSample::sandAccumulationPotential),
        .deflationLagPotential = blend(&SurfaceProcessPointSample::deflationLagPotential),
        .windSpeedTenMetersPerSecond = blend(&SurfaceProcessPointSample::windSpeedTenMetersPerSecond),
        .crustalThicknessMeters = blend(&SurfaceProcessPointSample::crustalThicknessMeters),
        .deviatoricShearRatePerSecond = blend(&SurfaceProcessPointSample::deviatoricShearRatePerSecond),
        .principalStrikeCoherence = blend(&SurfaceProcessPointSample::principalStrikeCoherence),
        .topographicGradientEast = blend(&SurfaceProcessPointSample::topographicGradientEast),
        .topographicGradientNorth = blend(&SurfaceProcessPointSample::topographicGradientNorth),
        .downhillFlowEast = blend(&SurfaceProcessPointSample::downhillFlowEast),
        .downhillFlowNorth = blend(&SurfaceProcessPointSample::downhillFlowNorth),
        .windEastMetersPerSecond = blend(&SurfaceProcessPointSample::windEastMetersPerSecond),
        .windNorthMetersPerSecond = blend(&SurfaceProcessPointSample::windNorthMetersPerSecond),
        .aerodynamicDragLengthMeters = blend(&SurfaceProcessPointSample::aerodynamicDragLengthMeters),
        .oxygenPartialPressurePascals = blend(&SurfaceProcessPointSample::oxygenPartialPressurePascals),
    };
    const bool useSphericalTransport = cornerDirections != nullptr && targetDirectionUnit != nullptr &&
                                       glm::dot(*targetDirectionUnit, *targetDirectionUnit) > 1.0e-12;
    std::array<glm::dvec2, 3U> resolvedCornerStrikes{};
    if (useSphericalTransport) {
        const glm::dvec3 targetNormal = glm::normalize(*targetDirectionUnit);
        glm::dvec3 targetEast{}, targetNorth{};
        detail::computeSphericalEastNorthAxes(targetNormal, targetEast, targetNorth);
        glm::dvec3 gradientSum{0.0}, downhillSum{0.0}, windSum{0.0};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const glm::dvec3 cornerNormal = glm::normalize((*cornerDirections)[corner]);
            glm::dvec3 cornerEast{}, cornerNorth{};
            detail::computeSphericalEastNorthAxes(cornerNormal, cornerEast, cornerNorth);
            const double weight = barycentricWeights[corner];
            gradientSum += weight * (static_cast<double>(corners[corner].topographicGradientEast) * cornerEast +
                                     static_cast<double>(corners[corner].topographicGradientNorth) * cornerNorth);
            downhillSum += weight * (static_cast<double>(corners[corner].downhillFlowEast) * cornerEast +
                                     static_cast<double>(corners[corner].downhillFlowNorth) * cornerNorth);
            windSum += weight * (static_cast<double>(corners[corner].windEastMetersPerSecond) * cornerEast +
                                 static_cast<double>(corners[corner].windNorthMetersPerSecond) * cornerNorth);
            if (interpolateNematicStrike) {
                const glm::dvec3 transported = detail::parallelTransportTangentVector(
                    cornerNormal, targetNormal,
                    static_cast<double>(corners[corner].principalStrikeEast) * cornerEast +
                        static_cast<double>(corners[corner].principalStrikeNorth) * cornerNorth);
                resolvedCornerStrikes[corner] = {glm::dot(transported, targetEast), glm::dot(transported, targetNorth)};
            }
        }
        interpolated.topographicGradientEast = static_cast<float>(glm::dot(gradientSum, targetEast));
        interpolated.topographicGradientNorth = static_cast<float>(glm::dot(gradientSum, targetNorth));
        interpolated.downhillFlowEast = static_cast<float>(glm::dot(downhillSum, targetEast));
        interpolated.downhillFlowNorth = static_cast<float>(glm::dot(downhillSum, targetNorth));
        interpolated.windEastMetersPerSecond = static_cast<float>(glm::dot(windSum, targetEast));
        interpolated.windNorthMetersPerSecond = static_cast<float>(glm::dot(windSum, targetNorth));
    } else if (interpolateNematicStrike) {
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            resolvedCornerStrikes[corner] = {static_cast<double>(corners[corner].principalStrikeEast),
                                             static_cast<double>(corners[corner].principalStrikeNorth)};
        }
    }
    if (interpolateNematicStrike) {
        const std::array<double, 3U> cornerCoherences{static_cast<double>(corners[0U].principalStrikeCoherence),
                                                      static_cast<double>(corners[1U].principalStrikeCoherence),
                                                      static_cast<double>(corners[2U].principalStrikeCoherence)};
        const std::array<double, 3U> cornerPolarities{static_cast<double>(corners[0U].scarpPolarityCrossStrike),
                                                      static_cast<double>(corners[1U].scarpPolarityCrossStrike),
                                                      static_cast<double>(corners[2U].scarpPolarityCrossStrike)};
        const NematicStrikeInterpolationResult resolved =
            interpolateNematicStrikeWithCoherence(resolvedCornerStrikes, barycentricWeights, cornerCoherences);
        interpolated.principalStrikeEast = static_cast<float>(resolved.strikeEastNorth.x);
        interpolated.principalStrikeNorth = static_cast<float>(resolved.strikeEastNorth.y);
        interpolated.principalStrikeCoherence = static_cast<float>(resolved.coherence);
        interpolated.scarpPolarityCrossStrike = static_cast<float>(interpolateSignInvariantScarpPolarity(
            resolvedCornerStrikes, cornerPolarities, barycentricWeights, resolved.strikeEastNorth));
    }
    return interpolated;
}

[[nodiscard]] inline SurfaceProcessPointSample interpolateSurfaceProcessPoint(
    const SurfaceProcessReliefFields& processFields, std::span<const float> cellPlasticDamages,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    bool interpolateNematicStrike = true, std::span<const core::Vector3Double> cellDirections = {},
    const glm::dvec3* targetDirectionUnit = nullptr) noexcept {
    const std::array<SurfaceProcessPointSample, 3U> corners{{
        gatherSurfaceProcessCornerSample(processFields, cellPlasticDamages, vertexCellIndices[0U]),
        gatherSurfaceProcessCornerSample(processFields, cellPlasticDamages, vertexCellIndices[1U]),
        gatherSurfaceProcessCornerSample(processFields, cellPlasticDamages, vertexCellIndices[2U]),
    }};
    if (targetDirectionUnit != nullptr && vertexCellIndices[0U] < cellDirections.size() &&
        vertexCellIndices[1U] < cellDirections.size() && vertexCellIndices[2U] < cellDirections.size()) {
        const std::array<glm::dvec3, 3U> cornerDirections{{
            {cellDirections[vertexCellIndices[0U]].coordinateX, cellDirections[vertexCellIndices[0U]].coordinateY,
             cellDirections[vertexCellIndices[0U]].coordinateZ},
            {cellDirections[vertexCellIndices[1U]].coordinateX, cellDirections[vertexCellIndices[1U]].coordinateY,
             cellDirections[vertexCellIndices[1U]].coordinateZ},
            {cellDirections[vertexCellIndices[2U]].coordinateX, cellDirections[vertexCellIndices[2U]].coordinateY,
             cellDirections[vertexCellIndices[2U]].coordinateZ},
        }};
        return interpolateSurfaceProcessCornerSamples(corners, barycentricWeights, interpolateNematicStrike,
                                                      &cornerDirections, targetDirectionUnit);
    }
    return interpolateSurfaceProcessCornerSamples(corners, barycentricWeights, interpolateNematicStrike);
}

} // namespace derivean::engine::surfaceExplorer
