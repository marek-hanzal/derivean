#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeEvaluation.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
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

// Evaluates exact analytical macro land-archetype elevation at every 19x19 corner (plus a 1-ring symmetric halo for
// seamless boundary gradients) on coarser Band A bricks (anchorSpacing >= 4 m) so 64..256 m bricks match Band B's
// 16 m meshlet sampling node-for-node without 64 m bilinear planar faceting or multi-meter Band A/B height steps.
inline void refineCoarseLandArchetypeCornerGrid(const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                                VolumetricTerrainColumnGrid& columnGrid) noexcept {
    if (!columnGrid.valid || columnGrid.anchorSpacingMeters < 4.0) {
        return;
    }
    bool hasAnyLandArchetype = false;
    bool hasAnyBolideArchetype = false;
    std::uint64_t bolidePlanetSeed = 0U;
    for (const VolumetricTerrainColumnContext& anchor : columnGrid.anchorColumns) {
        if (!anchor.isArchetypeFallbackGrey && !anchor.hasWater && isLandArchetypeIdentifier(anchor.primaryArchetype)) {
            hasAnyLandArchetype = true;
            if (anchor.archetypeRegionalWeights.weights[terrainArchetypes::archetypeIdentifierIndex(
                    terrainArchetypes::ArchetypeIdentifier::BolideImpactField)] > 0.0f) {
                hasAnyBolideArchetype = true;
                bolidePlanetSeed = anchor.archetypeWorldContext.planetSeed;
            }
        }
    }
    if (!hasAnyLandArchetype) {
        return;
    }

    const double horizontalCornerOriginOffsetMeters =
        computeVolumetricHorizontalCornerOriginOffsetMeters(columnGrid.voxelSpacingMeters);
    const double filterWidthMeters = std::max(columnGrid.voxelSpacingMeters, 0.25);
    thread_local terrainArchetypes::PreparedBolideTileCraterList cornerBolideCraters{};
    cornerBolideCraters.valid = false;
    if (hasAnyBolideArchetype) {
        const double halfSpanMeters = 0.5 * static_cast<double>(columnGrid.brickEdgeMeters);
        const double centerEast = static_cast<double>(columnGrid.originEastMeters) + halfSpanMeters;
        const double centerSouth = static_cast<double>(columnGrid.originSouthMeters) + halfSpanMeters;
        const glm::dvec3 centerUnit = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
            explorer, {centerEast / radiusMeters, 1.0, centerSouth / radiusMeters}));
        const double boundingRadiusMeters =
            std::hypot(halfSpanMeters + horizontalCornerOriginOffsetMeters + columnGrid.voxelSpacingMeters,
                       halfSpanMeters + horizontalCornerOriginOffsetMeters + columnGrid.voxelSpacingMeters) *
                1.05 +
            2.0;
        terrainArchetypes::prepareBolideTileCraterList({centerUnit.x, centerUnit.y, centerUnit.z}, boundingRadiusMeters,
                                                       radiusMeters, filterWidthMeters, bolidePlanetSeed,
                                                       cornerBolideCraters);
    }
    const auto* activeBolideCraters = cornerBolideCraters.valid ? &cornerBolideCraters : nullptr;

    constexpr std::uint32_t cornerCount = volumetricBrickSampledCornersPerSide;
    constexpr std::uint32_t haloCount = volumetricBrickSampledCornersPerSide + 2U;
    constexpr std::size_t haloTotal = static_cast<std::size_t>(haloCount) * static_cast<std::size_t>(haloCount);
    std::array<double, haloTotal> haloBedElevationMeters{};
    std::array<std::uint8_t, haloTotal> haloRefinedFlags{};

    for (std::uint32_t haloZ = 0U; haloZ < haloCount; ++haloZ) {
        const double chartSouthMeters =
            static_cast<double>(columnGrid.originSouthMeters) - horizontalCornerOriginOffsetMeters +
            static_cast<double>(static_cast<int>(haloZ) - 1) * columnGrid.voxelSpacingMeters;
        for (std::uint32_t haloX = 0U; haloX < haloCount; ++haloX) {
            const double chartEastMeters =
                static_cast<double>(columnGrid.originEastMeters) - horizontalCornerOriginOffsetMeters +
                static_cast<double>(static_cast<int>(haloX) - 1) * columnGrid.voxelSpacingMeters;
            const std::size_t haloSlot = static_cast<std::size_t>(haloZ) * haloCount + haloX;
            const glm::dvec3 exactDirectionUnit = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                explorer, {chartEastMeters / radiusMeters, 1.0, chartSouthMeters / radiusMeters}));
            terrainArchetypes::RegionalArchetypeWeights blendedWeights{};
            const terrainArchetypes::WorldArchetypeContext blendedContext = interpolateAnchorWorldArchetypeContext(
                columnGrid, {chartEastMeters, chartSouthMeters}, exactDirectionUnit, radiusMeters, blendedWeights);
            const bool isInteriorCorner = haloZ >= 1U && haloZ <= cornerCount && haloX >= 1U && haloX <= cornerCount;
            if (blendedContext.hasWater || blendedWeights.isFallback ||
                !isLandArchetypeIdentifier(blendedWeights.primaryIdentifier)) {
                haloBedElevationMeters[haloSlot] =
                    isInteriorCorner
                        ? columnGrid.cornerColumns[static_cast<std::size_t>(haloZ - 1U) * cornerCount + (haloX - 1U)]
                              .solidBedElevationMeters
                        : blendedContext.solidSeabedElevationMeters;
                continue;
            }
            const terrainArchetypes::ArchetypeLandCornerElevationSample sample =
                terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
                    blendedContext.unitDirection, blendedContext, blendedWeights,
                    columnGrid.sculptingLevelOfDetailWeight, filterWidthMeters, nullptr, activeBolideCraters);
            if (!sample.valid) {
                continue;
            }
            haloBedElevationMeters[haloSlot] = sample.solidBedElevationMeters;
            haloRefinedFlags[haloSlot] = 1U;
            if (isInteriorCorner) {
                VolumetricTerrainColumnContext& corner =
                    columnGrid.cornerColumns[static_cast<std::size_t>(haloZ - 1U) * cornerCount + (haloX - 1U)];
                corner.surfaceDirectionUnit = exactDirectionUnit;
                corner.planetFixedSurfaceMeters = exactDirectionUnit * radiusMeters;
                corner.solidBedElevationMeters = sample.solidBedElevationMeters;
                corner.archetypeWorldContext = blendedContext;
                corner.archetypeRegionalWeights = blendedWeights;
                corner.primaryArchetype = blendedWeights.primaryIdentifier;
                corner.isArchetypeFallbackGrey = false;
                corner.archetypeThreeDimensionalDetailAmplitudeMeters = sample.threeDimensionalDetailAmplitudeMeters;
            }
        }
    }

    const double symmetricSpanMeters = 2.0 * columnGrid.voxelSpacingMeters;
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount; ++cornerZ) {
        const std::uint32_t haloZ = cornerZ + 1U;
        for (std::uint32_t cornerX = 0U; cornerX < cornerCount; ++cornerX) {
            const std::uint32_t haloX = cornerX + 1U;
            const std::size_t centerHalo = static_cast<std::size_t>(haloZ) * haloCount + haloX;
            if (haloRefinedFlags[centerHalo] == 0U) {
                continue;
            }
            VolumetricTerrainColumnContext& corner =
                columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * cornerCount + cornerX];
            corner.macroGradientEast =
                (haloBedElevationMeters[centerHalo + 1U] - haloBedElevationMeters[centerHalo - 1U]) /
                symmetricSpanMeters;
            corner.macroGradientSouth =
                (haloBedElevationMeters[centerHalo + haloCount] - haloBedElevationMeters[centerHalo - haloCount]) /
                symmetricSpanMeters;
            corner.macroSlopeMagnitude =
                std::max(corner.macroSlopeMagnitude, std::hypot(corner.macroGradientEast, corner.macroGradientSouth));
        }
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
