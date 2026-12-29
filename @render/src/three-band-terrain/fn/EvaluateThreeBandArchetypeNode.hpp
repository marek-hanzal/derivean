#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world::detail {

struct EvaluatedThreeBandArchetypeNode {
    double elevationMeters = 0.0;
    glm::vec3 linearAlbedoRgb = engine::terrainArchetypes::fallbackLinearAlbedoRgb;
    engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
    float surfaceTemperatureKelvin = 285.0f;
    float snowIceCoverFraction = 0.0f;
    float bareBedrockExposure = 0.0f;
    double localSlopeGradient = 0.0;
    float brittleDamageFraction = 0.0f;
    std::uint32_t columnIndex = 0U;
    bool isFallbackGrey = true;
    bool authoritativeMoltenPlate = false;
};

[[nodiscard]] inline EvaluatedThreeBandArchetypeNode evaluateBandBArchetypeNode(
    const engine::surfaceExplorer::SurfaceRelief& relief, glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
    std::uint32_t& delaunayTriangleHintInOut, double horizontalDistanceMeters,
    double horizontalFilterWidthMeters = 16.0,
    const engine::terrainArchetypes::LiveArchetypeEvents& liveEvents = {}) noexcept {
    const engine::terrainArchetypes::WorldArchetypeContext archetypeContext =
        engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
            relief, core::Vector3Double{surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z},
            planetRadiusMeters, delaunayTriangleHintInOut, liveEvents);

    constexpr engine::terrainArchetypes::ArchetypeDebugSettings debugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    const engine::terrainArchetypes::RegionalArchetypeWeights regionalWeights =
        engine::terrainArchetypes::evaluateRegionalArchetype(archetypeContext, debugSettings);
    const auto primaryArchetype = regionalWeights.primaryIdentifier;
    const bool isEraOneArchetype =
        primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::Fallback ||
        primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean ||
        primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean;
    const double detailBudgetValue =
        isEraOneArchetype
            ? (1.0 - simulation::math::evaluateSmoothStep(bandBMinimumDistanceMeters, bandBMaximumHalfExtentMeters,
                                                          horizontalDistanceMeters))
            : 1.0;
    const double distanceRampFilterWidthMeters =
        std::clamp(16.0 + 0.011 * std::max(horizontalDistanceMeters - bandAMaximumDistanceMeters, 0.0), 16.0, 240.0);
    // Match Band A's exact voxel filter width (edge / 16) for zero-hole near-field handoff tiles inside Band A's
    // radius, joining the outer 16..240 m distance ramp continuously at bandAMaximumDistanceMeters.
    const double continuousFilterWidthMeters =
        isEraOneArchetype
            ? std::max(horizontalFilterWidthMeters, 0.25)
            : (horizontalDistanceMeters < bandAMaximumDistanceMeters
                   ? std::clamp(horizontalFilterWidthMeters, 0.25, 16.0)
                   : distanceRampFilterWidthMeters);
    const engine::terrainArchetypes::LocalFeatureArchetypeResult localFeature =
        engine::terrainArchetypes::evaluateLocalFeatureArchetype(
            archetypeContext.worldPositionMeters, archetypeContext, regionalWeights,
            engine::terrainArchetypes::ArchetypeDetailBudget{
                .detailBudget = detailBudgetValue,
                .distanceMeters = horizontalDistanceMeters,
                .bandIndex = 1U,
                .horizontalFilterWidthMeters = continuousFilterWidthMeters,
            },
            debugSettings);

    EvaluatedThreeBandArchetypeNode output{};
    output.localSlopeGradient = archetypeContext.localSlopeGradient;
    output.brittleDamageFraction = static_cast<float>(std::clamp(archetypeContext.brittleDamage, 0.0, 1.0));
    output.columnIndex = archetypeContext.columnIndex;

    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::Fallback) {
        output.elevationMeters = archetypeContext.solidSeabedElevationMeters;
        output.linearAlbedoRgb = engine::terrainArchetypes::fallbackLinearAlbedoRgb;
        output.opticalProperties.roughness = engine::terrainArchetypes::fallbackSurfaceRoughness;
        output.surfaceTemperatureKelvin = static_cast<float>(archetypeContext.surfaceTemperatureKelvin);
        output.isFallbackGrey = true;
        return output;
    }

    output.isFallbackGrey = false;
    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean) {
        const float bulkTemperatureKelvin = localFeature.fluid.hasFluid
                                                ? localFeature.fluid.fluidTemperatureKelvin
                                                : static_cast<float>(archetypeContext.surfaceTemperatureKelvin);
        output.elevationMeters = archetypeContext.solidSeabedElevationMeters;
        output.linearAlbedoRgb = engine::terrainArchetypes::chilledSilicateCrustAlbedoRgb;
        output.opticalProperties.roughness = engine::terrainArchetypes::chilledSilicateCrustRoughness;
        output.surfaceTemperatureKelvin = bulkTemperatureKelvin;
        output.authoritativeMoltenPlate = true;
        return output;
    }

    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean) {
        // LiquidWaterOcean: Band B VolumeChannel emits solid seabed so TileFluidRenderer renders ocean/sea-ice above.
        output.elevationMeters = archetypeContext.hasWater
                                     ? engine::surfaceExplorer::clampQuantizedSubmergedBedElevationMeters(
                                           archetypeContext.solidSeabedElevationMeters,
                                           archetypeContext.waterSurfaceReferenceElevationMeters,
                                           archetypeContext.waterSurfaceReferenceElevationMeters)
                                     : archetypeContext.solidSeabedElevationMeters;
        output.linearAlbedoRgb = localFeature.volume.linearAlbedoRgb;
        output.opticalProperties.roughness = localFeature.volume.roughness;
        output.opticalProperties.wetness = localFeature.volume.wetnessFraction;
        output.surfaceTemperatureKelvin = localFeature.volume.temperatureKelvin;
        return output;
    }

    // Regional land archetype: wavelength-Nyquist macro relief and continuous surface optics matching Band A.
    output.elevationMeters = archetypeContext.solidSeabedElevationMeters - localFeature.volume.signedDistanceMeters;
    output.linearAlbedoRgb = localFeature.volume.linearAlbedoRgb;
    output.opticalProperties.roughness = localFeature.volume.roughness;
    output.opticalProperties.wetness = localFeature.volume.wetnessFraction;
    output.opticalProperties.snowIceCover = localFeature.volume.snowIceCoverFraction;
    output.surfaceTemperatureKelvin = localFeature.volume.temperatureKelvin;
    output.snowIceCoverFraction = localFeature.volume.snowIceCoverFraction;
    output.bareBedrockExposure = std::clamp(localFeature.volume.bareBedrockExposure, 0.0f, 1.0f);
    return output;
}

[[nodiscard]] inline EvaluatedThreeBandArchetypeNode evaluateBandCArchetypeNode(
    const engine::surfaceExplorer::SurfaceRelief& relief, glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
    std::uint32_t& delaunayTriangleHintInOut, double horizontalFilterWidthMeters = 250.0,
    const engine::terrainArchetypes::LiveArchetypeEvents& liveEvents = {}) noexcept {
    const engine::terrainArchetypes::WorldArchetypeContext archetypeContext =
        engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
            relief, core::Vector3Double{surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z},
            planetRadiusMeters, delaunayTriangleHintInOut, liveEvents);

    constexpr engine::terrainArchetypes::ArchetypeDebugSettings debugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    const engine::terrainArchetypes::RegionalArchetypeWeights regionalWeights =
        engine::terrainArchetypes::evaluateRegionalArchetype(archetypeContext, debugSettings);
    const auto primaryArchetype = regionalWeights.primaryIdentifier;
    const bool isEraOneArchetype =
        primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::Fallback ||
        primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean ||
        primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean;
    const engine::terrainArchetypes::LocalFeatureArchetypeResult localFeature =
        engine::terrainArchetypes::evaluateLocalFeatureArchetype(
            archetypeContext.worldPositionMeters, archetypeContext, regionalWeights,
            engine::terrainArchetypes::ArchetypeDetailBudget{
                .detailBudget = isEraOneArchetype ? 0.0 : 1.0,
                .distanceMeters = bandCInnerHalfExtentMeters,
                .bandIndex = 2U,
                .horizontalFilterWidthMeters = std::max(horizontalFilterWidthMeters, 16.0),
            },
            debugSettings);

    EvaluatedThreeBandArchetypeNode output{};
    output.localSlopeGradient = archetypeContext.localSlopeGradient;
    output.brittleDamageFraction = static_cast<float>(std::clamp(archetypeContext.brittleDamage, 0.0, 1.0));
    output.columnIndex = archetypeContext.columnIndex;

    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::Fallback) {
        output.elevationMeters = archetypeContext.solidSeabedElevationMeters;
        output.linearAlbedoRgb = engine::terrainArchetypes::fallbackLinearAlbedoRgb;
        output.opticalProperties.roughness = engine::terrainArchetypes::fallbackSurfaceRoughness;
        output.surfaceTemperatureKelvin = static_cast<float>(archetypeContext.surfaceTemperatureKelvin);
        output.isFallbackGrey = true;
        return output;
    }

    output.isFallbackGrey = false;
    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean) {
        const float bulkTemperatureKelvin = localFeature.fluid.hasFluid
                                                ? localFeature.fluid.fluidTemperatureKelvin
                                                : static_cast<float>(archetypeContext.surfaceTemperatureKelvin);
        output.elevationMeters = archetypeContext.solidSeabedElevationMeters;
        output.linearAlbedoRgb = engine::terrainArchetypes::chilledSilicateCrustAlbedoRgb;
        output.opticalProperties.roughness = engine::terrainArchetypes::chilledSilicateCrustRoughness;
        output.surfaceTemperatureKelvin = bulkTemperatureKelvin;
        output.authoritativeMoltenPlate = true;
        return output;
    }

    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean) {
        // LiquidWaterOcean distant horizon envelope combining FluidChannel + VolumeChannel for horizon continuity.
        const float seaIceFraction = std::clamp(localFeature.fluid.surfaceIceCoverFraction, 0.0f, 1.0f);
        const double waterSurfaceElevationMeters = localFeature.fluid.hasFluid
                                                       ? localFeature.fluid.fluidSurfaceElevationMeters
                                                       : archetypeContext.waterSurfaceReferenceElevationMeters;
        const double freeboardMeters =
            (seaIceFraction > 0.05f && std::isfinite(archetypeContext.seaIceFreeboardDeltaMeters))
                ? std::max(0.0, archetypeContext.seaIceFreeboardDeltaMeters)
                : 0.0;
        constexpr glm::vec3 deepOceanHorizonAlbedoRgb{0.015f, 0.042f, 0.085f};
        output.elevationMeters = waterSurfaceElevationMeters + freeboardMeters;
        output.linearAlbedoRgb =
            glm::mix(deepOceanHorizonAlbedoRgb, engine::terrainArchetypes::snowCapLinearAlbedoRgb, seaIceFraction);
        output.opticalProperties.roughness = std::lerp(0.18f, 0.62f, seaIceFraction);
        output.opticalProperties.wetness = 1.0f - seaIceFraction;
        output.surfaceTemperatureKelvin = localFeature.volume.temperatureKelvin;
        output.snowIceCoverFraction = seaIceFraction;
        return output;
    }

    // Regional land archetype distant horizon silhouette matching Band B without cliff cutoff.
    output.elevationMeters = archetypeContext.solidSeabedElevationMeters - localFeature.volume.signedDistanceMeters;
    output.linearAlbedoRgb = localFeature.volume.linearAlbedoRgb;
    output.opticalProperties.roughness = localFeature.volume.roughness;
    output.opticalProperties.wetness = localFeature.volume.wetnessFraction;
    output.opticalProperties.snowIceCover = localFeature.volume.snowIceCoverFraction;
    output.surfaceTemperatureKelvin = localFeature.volume.temperatureKelvin;
    output.snowIceCoverFraction = localFeature.volume.snowIceCoverFraction;
    output.bareBedrockExposure = std::clamp(localFeature.volume.bareBedrockExposure, 0.0f, 1.0f);
    return output;
}

} // namespace derivean::render::world::detail
