#pragma once

#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

[[nodiscard]] inline terrainArchetypes::WorldArchetypeContext interpolateAnchorWorldArchetypeContext(
    const VolumetricTerrainColumnGrid& columnGrid, glm::dvec2 chartPositionMeters, const glm::dvec3& exactDirectionUnit,
    double radiusMeters, terrainArchetypes::RegionalArchetypeWeights& blendedWeightsOut) noexcept {
    const double inverseSpacing = 1.0 / columnGrid.anchorSpacingMeters;
    const double maximumCoordinate = static_cast<double>(columnGrid.anchorCountPerSide - 1U);
    const double clampedX = std::clamp((chartPositionMeters.x - columnGrid.anchorOriginChartMeters.x) * inverseSpacing,
                                       0.0, maximumCoordinate);
    const double clampedZ = std::clamp((chartPositionMeters.y - columnGrid.anchorOriginChartMeters.y) * inverseSpacing,
                                       0.0, maximumCoordinate);
    const auto anchorX =
        std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(clampedX)), columnGrid.anchorCountPerSide - 2U);
    const auto anchorZ =
        std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(clampedZ)), columnGrid.anchorCountPerSide - 2U);
    const double fractionX = clampedX - static_cast<double>(anchorX);
    const double fractionZ = clampedZ - static_cast<double>(anchorZ);
    const std::size_t stride = static_cast<std::size_t>(columnGrid.anchorCountPerSide);
    const auto& anchor00 = columnGrid.anchorColumns[static_cast<std::size_t>(anchorZ) * stride + anchorX];
    const auto& anchor10 = columnGrid.anchorColumns[static_cast<std::size_t>(anchorZ) * stride + anchorX + 1U];
    const auto& anchor01 = columnGrid.anchorColumns[static_cast<std::size_t>(anchorZ + 1U) * stride + anchorX];
    const auto& anchor11 = columnGrid.anchorColumns[static_cast<std::size_t>(anchorZ + 1U) * stride + anchorX + 1U];
    const double weight00 = (1.0 - fractionX) * (1.0 - fractionZ);
    const double weight10 = fractionX * (1.0 - fractionZ);
    const double weight01 = (1.0 - fractionX) * fractionZ;
    const double weight11 = fractionX * fractionZ;
    const auto blendDouble = [&](double valueZeroZero, double valueOneZero, double valueZeroOne,
                                 double valueOneOne) noexcept {
        return weight00 * valueZeroZero + weight10 * valueOneZero + weight01 * valueZeroOne + weight11 * valueOneOne;
    };

    const auto& dominantAnchor =
        (weight00 >= weight10 && weight00 >= weight01 && weight00 >= weight11)
            ? anchor00
            : ((weight10 >= weight01 && weight10 >= weight11) ? anchor10
                                                              : (weight01 >= weight11 ? anchor01 : anchor11));
    terrainArchetypes::WorldArchetypeContext context = dominantAnchor.archetypeWorldContext;
    const auto& contextZeroZero = anchor00.archetypeWorldContext;
    const auto& contextOneZero = anchor10.archetypeWorldContext;
    const auto& contextZeroOne = anchor01.archetypeWorldContext;
    const auto& contextOneOne = anchor11.archetypeWorldContext;
    context.unitDirection = {exactDirectionUnit.x, exactDirectionUnit.y, exactDirectionUnit.z};
    context.elevationMeters = blendDouble(contextZeroZero.elevationMeters, contextOneZero.elevationMeters,
                                          contextZeroOne.elevationMeters, contextOneOne.elevationMeters);
    context.solidSeabedElevationMeters =
        blendDouble(contextZeroZero.solidSeabedElevationMeters, contextOneZero.solidSeabedElevationMeters,
                    contextZeroOne.solidSeabedElevationMeters, contextOneOne.solidSeabedElevationMeters);
    context.worldPositionMeters =
        core::scaleVector(context.unitDirection, radiusMeters + context.solidSeabedElevationMeters);
    context.surfaceTemperatureKelvin =
        blendDouble(contextZeroZero.surfaceTemperatureKelvin, contextOneZero.surfaceTemperatureKelvin,
                    contextZeroOne.surfaceTemperatureKelvin, contextOneOne.surfaceTemperatureKelvin);
    context.localSlopeGradient = blendDouble(contextZeroZero.localSlopeGradient, contextOneZero.localSlopeGradient,
                                             contextZeroOne.localSlopeGradient, contextOneOne.localSlopeGradient);
    context.brittleDamage = blendDouble(contextZeroZero.brittleDamage, contextOneZero.brittleDamage,
                                        contextZeroOne.brittleDamage, contextOneOne.brittleDamage);
    context.crustalTotalThicknessMeters =
        blendDouble(contextZeroZero.crustalTotalThicknessMeters, contextOneZero.crustalTotalThicknessMeters,
                    contextZeroOne.crustalTotalThicknessMeters, contextOneOne.crustalTotalThicknessMeters);
    context.vegetationCarbonKilogramsPerSquareMeter = blendDouble(
        contextZeroZero.vegetationCarbonKilogramsPerSquareMeter, contextOneZero.vegetationCarbonKilogramsPerSquareMeter,
        contextZeroOne.vegetationCarbonKilogramsPerSquareMeter, contextOneOne.vegetationCarbonKilogramsPerSquareMeter);
    context.snowMassKilogramsPerSquareMeter =
        blendDouble(contextZeroZero.snowMassKilogramsPerSquareMeter, contextOneZero.snowMassKilogramsPerSquareMeter,
                    contextZeroOne.snowMassKilogramsPerSquareMeter, contextOneOne.snowMassKilogramsPerSquareMeter);
    context.poreMoistureFraction =
        blendDouble(contextZeroZero.poreMoistureFraction, contextOneZero.poreMoistureFraction,
                    contextZeroOne.poreMoistureFraction, contextOneOne.poreMoistureFraction);
    context.runoffDischargeCubicMetersPerSecond = blendDouble(
        contextZeroZero.runoffDischargeCubicMetersPerSecond, contextOneZero.runoffDischargeCubicMetersPerSecond,
        contextZeroOne.runoffDischargeCubicMetersPerSecond, contextOneOne.runoffDischargeCubicMetersPerSecond);
    context.budykoAridityIndex = blendDouble(contextZeroZero.budykoAridityIndex, contextOneZero.budykoAridityIndex,
                                             contextZeroOne.budykoAridityIndex, contextOneOne.budykoAridityIndex);
    context.basaltFraction = blendDouble(contextZeroZero.basaltFraction, contextOneZero.basaltFraction,
                                         contextZeroOne.basaltFraction, contextOneOne.basaltFraction);
    context.felsicFraction = blendDouble(contextZeroZero.felsicFraction, contextOneZero.felsicFraction,
                                         contextZeroOne.felsicFraction, contextOneOne.felsicFraction);
    context.carbonateFraction = blendDouble(contextZeroZero.carbonateFraction, contextOneZero.carbonateFraction,
                                            contextZeroOne.carbonateFraction, contextOneOne.carbonateFraction);
    context.biogenicCarbonateFraction =
        blendDouble(contextZeroZero.biogenicCarbonateFraction, contextOneZero.biogenicCarbonateFraction,
                    contextZeroOne.biogenicCarbonateFraction, contextOneOne.biogenicCarbonateFraction);
    context.lithosphereFabricStrength =
        blendDouble(contextZeroZero.lithosphereFabricStrength, contextOneZero.lithosphereFabricStrength,
                    contextZeroOne.lithosphereFabricStrength, contextOneOne.lithosphereFabricStrength);
    context.prevailingWindWorldVectorMetersPerSecond = {
        blendDouble(contextZeroZero.prevailingWindWorldVectorMetersPerSecond.coordinateX,
                    contextOneZero.prevailingWindWorldVectorMetersPerSecond.coordinateX,
                    contextZeroOne.prevailingWindWorldVectorMetersPerSecond.coordinateX,
                    contextOneOne.prevailingWindWorldVectorMetersPerSecond.coordinateX),
        blendDouble(contextZeroZero.prevailingWindWorldVectorMetersPerSecond.coordinateY,
                    contextOneZero.prevailingWindWorldVectorMetersPerSecond.coordinateY,
                    contextZeroOne.prevailingWindWorldVectorMetersPerSecond.coordinateY,
                    contextOneOne.prevailingWindWorldVectorMetersPerSecond.coordinateY),
        blendDouble(contextZeroZero.prevailingWindWorldVectorMetersPerSecond.coordinateZ,
                    contextOneZero.prevailingWindWorldVectorMetersPerSecond.coordinateZ,
                    contextZeroOne.prevailingWindWorldVectorMetersPerSecond.coordinateZ,
                    contextOneOne.prevailingWindWorldVectorMetersPerSecond.coordinateZ),
    };

    blendedWeightsOut = dominantAnchor.archetypeRegionalWeights;
    float maximumWeight = -1.0f;
    terrainArchetypes::ArchetypeIdentifier primaryIdentifier = terrainArchetypes::ArchetypeIdentifier::Fallback;
    for (std::size_t slot = 0U; slot < terrainArchetypes::archetypeIdentifierCount; ++slot) {
        const float blendedWeight = static_cast<float>(blendDouble(
            anchor00.archetypeRegionalWeights.weights[slot], anchor10.archetypeRegionalWeights.weights[slot],
            anchor01.archetypeRegionalWeights.weights[slot], anchor11.archetypeRegionalWeights.weights[slot]));
        blendedWeightsOut.weights[slot] = blendedWeight;
        if (blendedWeight > maximumWeight) {
            maximumWeight = blendedWeight;
            primaryIdentifier = terrainArchetypes::orderedArchetypeIdentifiers[slot];
        }
    }
    blendedWeightsOut.primaryIdentifier = primaryIdentifier;
    blendedWeightsOut.isFallback = primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::Fallback;
    return context;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
