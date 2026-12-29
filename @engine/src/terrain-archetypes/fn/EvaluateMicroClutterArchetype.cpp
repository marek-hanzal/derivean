#include "terrain-archetypes/fn/EvaluateMicroClutterArchetype.hpp"

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes {

std::vector<ArchetypeInstanceRecord> evaluateMicroClutterArchetype(const core::Vector3Double& tileOriginMeters,
                                                                   const WorldArchetypeContext& worldContext,
                                                                   const RegionalArchetypeWeights& regionalWeights,
                                                                   const ArchetypeVolumeSample& volumeSample,
                                                                   const ArchetypeLodContext& lodContext,
                                                                   const ArchetypeDebugSettings& debugSettings) {
    std::vector<ArchetypeInstanceRecord> instances;
    if (!debugSettings.enableMicroLayer || !debugSettings.enableInstanceChannel || debugSettings.forceFallbackMode ||
        regionalWeights.isFallback) {
        return instances;
    }

    const double visibilityWeight = detail::evaluateMicroClutterVisibilityWeight(lodContext);
    if (!(visibilityWeight > 0.0)) {
        return instances;
    }

    const float moltenWeight =
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)];
    const float waterWeight = regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)];

    std::uint16_t selectedCategoryCode = 0U;
    double densityWeight = 0.0;
    glm::vec3 instanceAlbedoRgb = volumeSample.linearAlbedoRgb;
    float instanceRoughness = volumeSample.roughness;
    float instanceTemperatureKelvin = volumeSample.temperatureKelvin;

    if (moltenWeight >= waterWeight && moltenWeight > 0.0f) {
        const double crustFactor = std::clamp(static_cast<double>(volumeSample.moltenCrustWeight) * 1.5, 0.25, 1.0);
        selectedCategoryCode = microClutterCategoryChilledCrustBlock;
        densityWeight = static_cast<double>(moltenWeight) * crustFactor;
        instanceAlbedoRgb = chilledSilicateCrustAlbedoRgb;
        instanceRoughness = chilledSilicateCrustRoughness;
    } else if (waterWeight > 0.0f) {
        const double waterDepthMeters = detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters);
        const double shallowClastFactor =
            1.0 - detail::evaluateHermiteSmoothStep(shallowShorelineClastStartDepthMeters,
                                                    shallowShorelineClastCutoffDepthMeters, waterDepthMeters);
        if (shallowClastFactor > 0.05) {
            selectedCategoryCode = detail::sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction) > 0.35
                                       ? microClutterCategoryCarbonateRubble
                                       : microClutterCategoryShorelineClast;
            densityWeight = static_cast<double>(waterWeight) * shallowClastFactor;
        }
    }

    if (selectedCategoryCode == 0U || !(densityWeight > 0.0)) {
        return instances;
    }

    const double desiredCount =
        visibilityWeight * densityWeight * static_cast<double>(maximumInstancesPerArchetypeSample);
    const std::size_t instanceCount =
        std::min(maximumInstancesPerArchetypeSample, static_cast<std::size_t>(std::floor(desiredCount + 1.0e-9)));
    if (instanceCount == 0U) {
        return instances;
    }

    const core::Vector3Double unitUp = core::finitePosition(worldContext.unitDirection) &&
                                               core::computeVectorLength(worldContext.unitDirection) > 1.0e-12
                                           ? core::normalizeVector(worldContext.unitDirection)
                                           : core::Vector3Double{0.0, 1.0, 0.0};
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(unitUp, eastTangent, northTangent);

    const std::int64_t quantizedTileX =
        core::finitePosition(tileOriginMeters)
            ? static_cast<std::int64_t>(std::llround(tileOriginMeters.coordinateX * 4.0))
            : 0;
    const std::int64_t quantizedTileY =
        core::finitePosition(tileOriginMeters)
            ? static_cast<std::int64_t>(std::llround(tileOriginMeters.coordinateY * 4.0))
            : 0;
    const std::int64_t quantizedTileZ =
        core::finitePosition(tileOriginMeters)
            ? static_cast<std::int64_t>(std::llround(tileOriginMeters.coordinateZ * 4.0))
            : 0;
    const std::uint64_t baseTileSeed = detail::hashLatticeCoordinates(
        quantizedTileX, quantizedTileY, quantizedTileZ,
        worldContext.planetSeed ^ (static_cast<std::uint64_t>(worldContext.columnIndex) * 0x9E3779B97F4A7C15ULL));

    instances.reserve(instanceCount);
    for (std::size_t instanceIndex = 0U; instanceIndex < instanceCount; ++instanceIndex) {
        const std::uint64_t instanceSeed = detail::mixSplitMix64Bits(
            baseTileSeed ^ (static_cast<std::uint64_t>(instanceIndex + 1U) * 0xBF58476D1CE4E5B9ULL));
        const std::uint64_t hashEast = detail::mixSplitMix64Bits(instanceSeed ^ 0x1111111111111111ULL);
        const std::uint64_t hashNorth = detail::mixSplitMix64Bits(instanceSeed ^ 0x2222222222222222ULL);
        const std::uint64_t hashScale = detail::mixSplitMix64Bits(instanceSeed ^ 0x3333333333333333ULL);
        const std::uint64_t hashYaw = detail::mixSplitMix64Bits(instanceSeed ^ 0x4444444444444444ULL);

        const double eastOffsetMeters =
            (2.0 * detail::convertBitsToUnitDouble(hashEast) - 1.0) * microClutterPatchHalfExtentMeters;
        const double northOffsetMeters =
            (2.0 * detail::convertBitsToUnitDouble(hashNorth) - 1.0) * microClutterPatchHalfExtentMeters;
        const core::Vector3Double positionMeters =
            core::addVectors(core::addVectors(tileOriginMeters, core::scaleVector(eastTangent, eastOffsetMeters)),
                             core::scaleVector(northTangent, northOffsetMeters));

        const double scaleMeters = std::lerp(microClutterMinimumScaleMeters, microClutterMaximumScaleMeters,
                                             detail::convertBitsToUnitDouble(hashScale));
        const double yawRadians = 2.0 * std::numbers::pi * detail::convertBitsToUnitDouble(hashYaw);

        instances.push_back(ArchetypeInstanceRecord{
            .positionMeters = positionMeters,
            .normalUnit = unitUp,
            .scaleMeters = static_cast<float>(scaleMeters),
            .yawRadians = static_cast<float>(yawRadians),
            .categoryCode = selectedCategoryCode,
            .linearAlbedoRgb = detail::sanitizeLinearAlbedoRgb(instanceAlbedoRgb),
            .roughness = std::clamp(instanceRoughness, 0.05f, 1.0f),
            .temperatureKelvin = instanceTemperatureKelvin,
            .deterministicSeed = instanceSeed,
        });
    }
    return instances;
}

} // namespace derivean::engine::terrainArchetypes
