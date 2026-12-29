#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include "surface-volumetric-terrain/fn/InternalVolumetricAnchorWaterBlend.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {
namespace {

struct AnchorBlendStencil {
    const VolumetricTerrainColumnContext* corner00 = nullptr;
    const VolumetricTerrainColumnContext* corner10 = nullptr;
    const VolumetricTerrainColumnContext* corner01 = nullptr;
    const VolumetricTerrainColumnContext* corner11 = nullptr;
    double fractionX = 0.0;
    double fractionZ = 0.0;
    double weight00 = 1.0;
    double weight10 = 0.0;
    double weight01 = 0.0;
    double weight11 = 0.0;

    [[nodiscard]] double blend(double value00, double value10, double value01, double value11) const noexcept {
        return weight00 * value00 + weight10 * value10 + weight01 * value01 + weight11 * value11;
    }

    [[nodiscard]] float blendFloat(float value00, float value10, float value01, float value11) const noexcept {
        return static_cast<float>(blend(value00, value10, value01, value11));
    }

    [[nodiscard]] glm::vec3 blendColor(const glm::vec3& value00, const glm::vec3& value10, const glm::vec3& value01,
                                       const glm::vec3& value11) const noexcept {
        return static_cast<float>(weight00) * value00 + static_cast<float>(weight10) * value10 +
               static_cast<float>(weight01) * value01 + static_cast<float>(weight11) * value11;
    }
};

} // namespace

VolumetricTerrainColumnContext interpolateVolumetricTerrainColumn(const VolumetricTerrainColumnGrid& columnGrid,
                                                                  glm::dvec2 chartPositionMeters) noexcept {
    if (!columnGrid.valid || columnGrid.anchorColumns.empty() || columnGrid.anchorCountPerSide < 2U) {
        return VolumetricTerrainColumnContext{};
    }
    const double inverseSpacing = 1.0 / columnGrid.anchorSpacingMeters;
    const double scaledX = (chartPositionMeters.x - columnGrid.anchorOriginChartMeters.x) * inverseSpacing;
    const double scaledZ = (chartPositionMeters.y - columnGrid.anchorOriginChartMeters.y) * inverseSpacing;
    const double maximumCoordinate = static_cast<double>(columnGrid.anchorCountPerSide - 1U);
    const double clampedX = std::clamp(scaledX, 0.0, maximumCoordinate);
    const double clampedZ = std::clamp(scaledZ, 0.0, maximumCoordinate);
    const auto anchorIndexX =
        std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(clampedX)), columnGrid.anchorCountPerSide - 2U);
    const auto anchorIndexZ =
        std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(clampedZ)), columnGrid.anchorCountPerSide - 2U);
    const double fractionX = clampedX - static_cast<double>(anchorIndexX);
    const double fractionZ = clampedZ - static_cast<double>(anchorIndexZ);

    const std::size_t stride = static_cast<std::size_t>(columnGrid.anchorCountPerSide);
    const AnchorBlendStencil stencil{
        .corner00 = &columnGrid.anchorColumns[static_cast<std::size_t>(anchorIndexZ) * stride + anchorIndexX],
        .corner10 = &columnGrid.anchorColumns[static_cast<std::size_t>(anchorIndexZ) * stride + anchorIndexX + 1U],
        .corner01 = &columnGrid.anchorColumns[static_cast<std::size_t>(anchorIndexZ + 1U) * stride + anchorIndexX],
        .corner11 = &columnGrid.anchorColumns[static_cast<std::size_t>(anchorIndexZ + 1U) * stride + anchorIndexX + 1U],
        .fractionX = fractionX,
        .fractionZ = fractionZ,
        .weight00 = (1.0 - fractionX) * (1.0 - fractionZ),
        .weight10 = fractionX * (1.0 - fractionZ),
        .weight01 = (1.0 - fractionX) * fractionZ,
        .weight11 = fractionX * fractionZ,
    };
    const auto& corner00 = *stencil.corner00;
    const auto& corner10 = *stencil.corner10;
    const auto& corner01 = *stencil.corner01;
    const auto& corner11 = *stencil.corner11;
    const auto& dominant = (stencil.weight00 >= stencil.weight10 && stencil.weight00 >= stencil.weight01 &&
                            stencil.weight00 >= stencil.weight11)
                               ? corner00
                               : ((stencil.weight10 >= stencil.weight01 && stencil.weight10 >= stencil.weight11)
                                      ? corner10
                                      : (stencil.weight01 >= stencil.weight11 ? corner01 : corner11));

    VolumetricTerrainColumnContext output = dominant;
    output.chartPositionMeters = chartPositionMeters;
    output.planetFixedSurfaceMeters =
        stencil.weight00 * corner00.planetFixedSurfaceMeters + stencil.weight10 * corner10.planetFixedSurfaceMeters +
        stencil.weight01 * corner01.planetFixedSurfaceMeters + stencil.weight11 * corner11.planetFixedSurfaceMeters;
    const glm::dvec3 blendedDirection =
        stencil.weight00 * corner00.surfaceDirectionUnit + stencil.weight10 * corner10.surfaceDirectionUnit +
        stencil.weight01 * corner01.surfaceDirectionUnit + stencil.weight11 * corner11.surfaceDirectionUnit;
    const double directionLength = glm::length(blendedDirection);
    if (directionLength > 1.0e-12) {
        output.surfaceDirectionUnit = blendedDirection / directionLength;
    }
    output.solidBedElevationMeters = stencil.blend(corner00.solidBedElevationMeters, corner10.solidBedElevationMeters,
                                                   corner01.solidBedElevationMeters, corner11.solidBedElevationMeters);
    output.macroGradientEast =
        ((1.0 - fractionZ) * (corner10.solidBedElevationMeters - corner00.solidBedElevationMeters) +
         fractionZ * (corner11.solidBedElevationMeters - corner01.solidBedElevationMeters)) *
        inverseSpacing;
    output.macroGradientSouth =
        ((1.0 - fractionX) * (corner01.solidBedElevationMeters - corner00.solidBedElevationMeters) +
         fractionX * (corner11.solidBedElevationMeters - corner10.solidBedElevationMeters)) *
        inverseSpacing;
    output.macroSlopeMagnitude = std::max(std::hypot(output.macroGradientEast, output.macroGradientSouth),
                                          stencil.blend(corner00.macroSlopeMagnitude, corner10.macroSlopeMagnitude,
                                                        corner01.macroSlopeMagnitude, corner11.macroSlopeMagnitude));
    output.surfaceTemperatureKelvin =
        stencil.blendFloat(corner00.surfaceTemperatureKelvin, corner10.surfaceTemperatureKelvin,
                           corner01.surfaceTemperatureKelvin, corner11.surfaceTemperatureKelvin);
    output.matteAlbedoRgb = stencil.blendColor(corner00.matteAlbedoRgb, corner10.matteAlbedoRgb,
                                               corner01.matteAlbedoRgb, corner11.matteAlbedoRgb);
    output.dryBedAlbedoRgb = stencil.blendColor(corner00.dryBedAlbedoRgb, corner10.dryBedAlbedoRgb,
                                                corner01.dryBedAlbedoRgb, corner11.dryBedAlbedoRgb);
    output.layerStack.mineralSubstrateAlbedoRgb = stencil.blendColor(
        corner00.layerStack.mineralSubstrateAlbedoRgb, corner10.layerStack.mineralSubstrateAlbedoRgb,
        corner01.layerStack.mineralSubstrateAlbedoRgb, corner11.layerStack.mineralSubstrateAlbedoRgb);
    output.layerStack.soilCoverFraction =
        stencil.blendFloat(corner00.layerStack.soilCoverFraction, corner10.layerStack.soilCoverFraction,
                           corner01.layerStack.soilCoverFraction, corner11.layerStack.soilCoverFraction);
    output.layerStack.vegetationCoverFraction =
        stencil.blendFloat(corner00.layerStack.vegetationCoverFraction, corner10.layerStack.vegetationCoverFraction,
                           corner01.layerStack.vegetationCoverFraction, corner11.layerStack.vegetationCoverFraction);
    output.layerStack.talusScreeCoverFraction =
        stencil.blendFloat(corner00.layerStack.talusScreeCoverFraction, corner10.layerStack.talusScreeCoverFraction,
                           corner01.layerStack.talusScreeCoverFraction, corner11.layerStack.talusScreeCoverFraction);
    output.layerStack.snowBlanketFraction =
        stencil.blendFloat(corner00.layerStack.snowBlanketFraction, corner10.layerStack.snowBlanketFraction,
                           corner01.layerStack.snowBlanketFraction, corner11.layerStack.snowBlanketFraction);
    output.layerStack.glacialBlueIceFraction =
        stencil.blendFloat(corner00.layerStack.glacialBlueIceFraction, corner10.layerStack.glacialBlueIceFraction,
                           corner01.layerStack.glacialBlueIceFraction, corner11.layerStack.glacialBlueIceFraction);
    output.opticalProperties.roughness =
        stencil.blendFloat(corner00.opticalProperties.roughness, corner10.opticalProperties.roughness,
                           corner01.opticalProperties.roughness, corner11.opticalProperties.roughness);
    output.opticalProperties.wetness =
        stencil.blendFloat(corner00.opticalProperties.wetness, corner10.opticalProperties.wetness,
                           corner01.opticalProperties.wetness, corner11.opticalProperties.wetness);
    output.opticalProperties.exposedBedrockStrata = stencil.blendFloat(
        corner00.opticalProperties.exposedBedrockStrata, corner10.opticalProperties.exposedBedrockStrata,
        corner01.opticalProperties.exposedBedrockStrata, corner11.opticalProperties.exposedBedrockStrata);
    output.opticalProperties.snowIceCover =
        stencil.blendFloat(corner00.opticalProperties.snowIceCover, corner10.opticalProperties.snowIceCover,
                           corner01.opticalProperties.snowIceCover, corner11.opticalProperties.snowIceCover);
    output.opticalProperties.mineralGrainScale =
        stencil.blendFloat(corner00.opticalProperties.mineralGrainScale, corner10.opticalProperties.mineralGrainScale,
                           corner01.opticalProperties.mineralGrainScale, corner11.opticalProperties.mineralGrainScale);
    detail::blendAnchorWaterAndSeaIceState({&corner00, &corner10, &corner01, &corner11},
                                           {stencil.weight00, stencil.weight10, stencil.weight01, stencil.weight11},
                                           output);
    output.processPoint.soilThicknessMeters =
        stencil.blendFloat(corner00.processPoint.soilThicknessMeters, corner10.processPoint.soilThicknessMeters,
                           corner01.processPoint.soilThicknessMeters, corner11.processPoint.soilThicknessMeters);
    output.processPoint.budykoAridityIndex =
        stencil.blendFloat(corner00.processPoint.budykoAridityIndex, corner10.processPoint.budykoAridityIndex,
                           corner01.processPoint.budykoAridityIndex, corner11.processPoint.budykoAridityIndex);
    output.processPoint.runoffDischargeCubicMetersPerSecond =
        stencil.blendFloat(corner00.processPoint.runoffDischargeCubicMetersPerSecond,
                           corner10.processPoint.runoffDischargeCubicMetersPerSecond,
                           corner01.processPoint.runoffDischargeCubicMetersPerSecond,
                           corner11.processPoint.runoffDischargeCubicMetersPerSecond);
    output.processPoint.topographicLaplacianPerMeter = stencil.blendFloat(
        corner00.processPoint.topographicLaplacianPerMeter, corner10.processPoint.topographicLaplacianPerMeter,
        corner01.processPoint.topographicLaplacianPerMeter, corner11.processPoint.topographicLaplacianPerMeter);
    output.processPoint.sandAccumulationPotential = stencil.blendFloat(
        corner00.processPoint.sandAccumulationPotential, corner10.processPoint.sandAccumulationPotential,
        corner01.processPoint.sandAccumulationPotential, corner11.processPoint.sandAccumulationPotential);
    output.stratigraphyContext.sedimentaryStratigraphyWeight =
        stencil.blend(corner00.stratigraphyContext.sedimentaryStratigraphyWeight,
                      corner10.stratigraphyContext.sedimentaryStratigraphyWeight,
                      corner01.stratigraphyContext.sedimentaryStratigraphyWeight,
                      corner11.stratigraphyContext.sedimentaryStratigraphyWeight);
    output.soilThicknessMeters = stencil.blend(corner00.soilThicknessMeters, corner10.soilThicknessMeters,
                                               corner01.soilThicknessMeters, corner11.soilThicknessMeters);
    output.snowBlanketThicknessMeters =
        stencil.blend(corner00.snowBlanketThicknessMeters, corner10.snowBlanketThicknessMeters,
                      corner01.snowBlanketThicknessMeters, corner11.snowBlanketThicknessMeters);
    output.glacialBlueIceThicknessMeters =
        stencil.blend(corner00.glacialBlueIceThicknessMeters, corner10.glacialBlueIceThicknessMeters,
                      corner01.glacialBlueIceThicknessMeters, corner11.glacialBlueIceThicknessMeters);
    output.beddingDipRadians = stencil.blend(corner00.beddingDipRadians, corner10.beddingDipRadians,
                                             corner01.beddingDipRadians, corner11.beddingDipRadians);
    output.beddingDipOffsetMeters = stencil.blend(corner00.beddingDipOffsetMeters, corner10.beddingDipOffsetMeters,
                                                  corner01.beddingDipOffsetMeters, corner11.beddingDipOffsetMeters);
    output.brittleDamage =
        stencil.blend(corner00.brittleDamage, corner10.brittleDamage, corner01.brittleDamage, corner11.brittleDamage);
    output.rockResistanceScale = stencil.blend(corner00.rockResistanceScale, corner10.rockResistanceScale,
                                               corner01.rockResistanceScale, corner11.rockResistanceScale);
    output.tectonicFoldWarpMeters = stencil.blend(corner00.tectonicFoldWarpMeters, corner10.tectonicFoldWarpMeters,
                                                  corner01.tectonicFoldWarpMeters, corner11.tectonicFoldWarpMeters);
    output.moltenSuppressionWeight = stencil.blend(corner00.moltenSuppressionWeight, corner10.moltenSuppressionWeight,
                                                   corner01.moltenSuppressionWeight, corner11.moltenSuppressionWeight);
    output.regionalSedimentaryBedResistance =
        stencil.blendFloat(corner00.regionalSedimentaryBedResistance, corner10.regionalSedimentaryBedResistance,
                           corner01.regionalSedimentaryBedResistance, corner11.regionalSedimentaryBedResistance);
    output.regionalCanyonWallExposure =
        stencil.blendFloat(corner00.regionalCanyonWallExposure, corner10.regionalCanyonWallExposure,
                           corner01.regionalCanyonWallExposure, corner11.regionalCanyonWallExposure);
    output.regionalExposedBedrockBoost =
        stencil.blendFloat(corner00.regionalExposedBedrockBoost, corner10.regionalExposedBedrockBoost,
                           corner01.regionalExposedBedrockBoost, corner11.regionalExposedBedrockBoost);
    output.regionalFaultFractureWeight =
        stencil.blendFloat(corner00.regionalFaultFractureWeight, corner10.regionalFaultFractureWeight,
                           corner01.regionalFaultFractureWeight, corner11.regionalFaultFractureWeight);
    output.regionalValleyChannelWeight =
        stencil.blendFloat(corner00.regionalValleyChannelWeight, corner10.regionalValleyChannelWeight,
                           corner01.regionalValleyChannelWeight, corner11.regionalValleyChannelWeight);
    output.regionalSedimentAlluviumDepthMeters =
        stencil.blendFloat(corner00.regionalSedimentAlluviumDepthMeters, corner10.regionalSedimentAlluviumDepthMeters,
                           corner01.regionalSedimentAlluviumDepthMeters, corner11.regionalSedimentAlluviumDepthMeters);
    output.regionalTalusDepthMeters =
        stencil.blendFloat(corner00.regionalTalusDepthMeters, corner10.regionalTalusDepthMeters,
                           corner01.regionalTalusDepthMeters, corner11.regionalTalusDepthMeters);
    output.hasAuthoritativeMesoscaleStratigraphy =
        corner00.hasAuthoritativeMesoscaleStratigraphy || corner10.hasAuthoritativeMesoscaleStratigraphy ||
        corner01.hasAuthoritativeMesoscaleStratigraphy || corner11.hasAuthoritativeMesoscaleStratigraphy;
    output.sculptingLevelOfDetailWeight = columnGrid.sculptingLevelOfDetailWeight;
    output.primaryArchetype = dominant.primaryArchetype;
    output.isArchetypeFallbackGrey = dominant.isArchetypeFallbackGrey;
    output.archetypeLinearAlbedoRgb =
        output.isArchetypeFallbackGrey
            ? terrainArchetypes::fallbackLinearAlbedoRgb
            : stencil.blendColor(corner00.archetypeLinearAlbedoRgb, corner10.archetypeLinearAlbedoRgb,
                                 corner01.archetypeLinearAlbedoRgb, corner11.archetypeLinearAlbedoRgb);
    output.archetypeRoughness =
        output.isArchetypeFallbackGrey
            ? terrainArchetypes::fallbackSurfaceRoughness
            : stencil.blendFloat(corner00.archetypeRoughness, corner10.archetypeRoughness, corner01.archetypeRoughness,
                                 corner11.archetypeRoughness);
    output.archetypeTemperatureKelvin =
        stencil.blendFloat(corner00.archetypeTemperatureKelvin, corner10.archetypeTemperatureKelvin,
                           corner01.archetypeTemperatureKelvin, corner11.archetypeTemperatureKelvin);
    output.archetypeMoltenCrustWeight =
        stencil.blendFloat(corner00.archetypeMoltenCrustWeight, corner10.archetypeMoltenCrustWeight,
                           corner01.archetypeMoltenCrustWeight, corner11.archetypeMoltenCrustWeight);
    output.archetypeWetnessFraction =
        stencil.blendFloat(corner00.archetypeWetnessFraction, corner10.archetypeWetnessFraction,
                           corner01.archetypeWetnessFraction, corner11.archetypeWetnessFraction);
    return output;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
