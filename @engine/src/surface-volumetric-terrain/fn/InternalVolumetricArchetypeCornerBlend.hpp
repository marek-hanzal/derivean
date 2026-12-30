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
    const auto blendMember = [&](double terrainArchetypes::WorldArchetypeContext::* memberPointer) noexcept {
        return blendDouble(contextZeroZero.*memberPointer, contextOneZero.*memberPointer, contextZeroOne.*memberPointer,
                           contextOneOne.*memberPointer);
    };

    context.unitDirection = {exactDirectionUnit.x, exactDirectionUnit.y, exactDirectionUnit.z};
    context.elevationMeters = blendMember(&terrainArchetypes::WorldArchetypeContext::elevationMeters);
    context.solidSeabedElevationMeters =
        blendMember(&terrainArchetypes::WorldArchetypeContext::solidSeabedElevationMeters);
    context.worldPositionMeters =
        core::scaleVector(context.unitDirection, radiusMeters + context.solidSeabedElevationMeters);
    context.surfaceTemperatureKelvin = blendMember(&terrainArchetypes::WorldArchetypeContext::surfaceTemperatureKelvin);
    context.localSlopeGradient = blendMember(&terrainArchetypes::WorldArchetypeContext::localSlopeGradient);
    context.brittleDamage = blendMember(&terrainArchetypes::WorldArchetypeContext::brittleDamage);
    context.crustalTotalThicknessMeters =
        blendMember(&terrainArchetypes::WorldArchetypeContext::crustalTotalThicknessMeters);
    context.soilThicknessMeters = blendMember(&terrainArchetypes::WorldArchetypeContext::soilThicknessMeters);
    context.coarseSiliciclasticThicknessMeters =
        blendMember(&terrainArchetypes::WorldArchetypeContext::coarseSiliciclasticThicknessMeters);
    context.fineSiliciclasticThicknessMeters =
        blendMember(&terrainArchetypes::WorldArchetypeContext::fineSiliciclasticThicknessMeters);
    context.carbonateThicknessMeters = blendMember(&terrainArchetypes::WorldArchetypeContext::carbonateThicknessMeters);
    context.evaporiteThicknessMeters = blendMember(&terrainArchetypes::WorldArchetypeContext::evaporiteThicknessMeters);
    context.sedimentLithificationFraction =
        blendMember(&terrainArchetypes::WorldArchetypeContext::sedimentLithificationFraction);
    context.glacialErosionDepthMeters =
        blendMember(&terrainArchetypes::WorldArchetypeContext::glacialErosionDepthMeters);
    context.extrusiveEdificeThicknessMeters =
        blendMember(&terrainArchetypes::WorldArchetypeContext::extrusiveEdificeThicknessMeters);
    context.strainRatePerSecond = blendMember(&terrainArchetypes::WorldArchetypeContext::strainRatePerSecond);
    context.signedConvergencePerSecond =
        blendMember(&terrainArchetypes::WorldArchetypeContext::signedConvergencePerSecond);
    context.surfaceIceFraction = blendMember(&terrainArchetypes::WorldArchetypeContext::surfaceIceFraction);
    context.vegetationCarbonKilogramsPerSquareMeter =
        blendMember(&terrainArchetypes::WorldArchetypeContext::vegetationCarbonKilogramsPerSquareMeter);
    context.snowMassKilogramsPerSquareMeter =
        blendMember(&terrainArchetypes::WorldArchetypeContext::snowMassKilogramsPerSquareMeter);
    context.poreMoistureFraction = blendMember(&terrainArchetypes::WorldArchetypeContext::poreMoistureFraction);
    context.runoffDischargeCubicMetersPerSecond =
        blendMember(&terrainArchetypes::WorldArchetypeContext::runoffDischargeCubicMetersPerSecond);
    context.budykoAridityIndex = blendMember(&terrainArchetypes::WorldArchetypeContext::budykoAridityIndex);
    context.basaltFraction = blendMember(&terrainArchetypes::WorldArchetypeContext::basaltFraction);
    context.felsicFraction = blendMember(&terrainArchetypes::WorldArchetypeContext::felsicFraction);
    context.carbonateFraction = blendMember(&terrainArchetypes::WorldArchetypeContext::carbonateFraction);
    context.biogenicCarbonateFraction =
        blendMember(&terrainArchetypes::WorldArchetypeContext::biogenicCarbonateFraction);
    context.lithosphereFabricStrength =
        blendMember(&terrainArchetypes::WorldArchetypeContext::lithosphereFabricStrength);
    context.livePrecipitationRateMetersPerSecond =
        blendMember(&terrainArchetypes::WorldArchetypeContext::livePrecipitationRateMetersPerSecond);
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

    // Hemisphere-aligned nematic strike vector interpolation prevents antipodal sign cancellation across tile seams.
    const core::Vector3Double referenceStrike = dominantAnchor.archetypeWorldContext.tectonicStrikeWorldUnit;
    const auto alignStrike = [&](const core::Vector3Double& candidate) noexcept -> core::Vector3Double {
        return core::computeDotProduct(candidate, referenceStrike) < 0.0 ? core::scaleVector(candidate, -1.0)
                                                                         : candidate;
    };
    const core::Vector3Double strikeZeroZero = alignStrike(contextZeroZero.tectonicStrikeWorldUnit);
    const core::Vector3Double strikeOneZero = alignStrike(contextOneZero.tectonicStrikeWorldUnit);
    const core::Vector3Double strikeZeroOne = alignStrike(contextZeroOne.tectonicStrikeWorldUnit);
    const core::Vector3Double strikeOneOne = alignStrike(contextOneOne.tectonicStrikeWorldUnit);
    const core::Vector3Double blendedStrike{
        blendDouble(strikeZeroZero.coordinateX, strikeOneZero.coordinateX, strikeZeroOne.coordinateX,
                    strikeOneOne.coordinateX),
        blendDouble(strikeZeroZero.coordinateY, strikeOneZero.coordinateY, strikeZeroOne.coordinateY,
                    strikeOneOne.coordinateY),
        blendDouble(strikeZeroZero.coordinateZ, strikeOneZero.coordinateZ, strikeZeroOne.coordinateZ,
                    strikeOneOne.coordinateZ),
    };
    const double blendedStrikeLength = core::computeVectorLength(blendedStrike);
    if (std::isfinite(blendedStrikeLength) && blendedStrikeLength > 1.0e-9) {
        context.tectonicStrikeWorldUnit = core::scaleVector(blendedStrike, 1.0 / blendedStrikeLength);
    }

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
