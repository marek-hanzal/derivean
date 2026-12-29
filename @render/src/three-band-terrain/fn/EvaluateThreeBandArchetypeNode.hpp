#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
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
    bool isFallbackGrey = true;
    bool authoritativeMoltenPlate = false;
};

[[nodiscard]] inline EvaluatedThreeBandArchetypeNode evaluateBandBArchetypeNode(
    const engine::surfaceExplorer::SurfaceMaterialSample& sample, glm::dvec3 surfaceDirectionUnit,
    double planetRadiusMeters, std::uint64_t planetSeed, double continuousElevationMeters,
    double horizontalDistanceMeters) noexcept {
    engine::terrainArchetypes::WorldArchetypeContext archetypeContext =
        engine::terrainArchetypes::buildWorldArchetypeContextFromSurfaceMaterialSample(
            sample, core::Vector3Double{surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z},
            planetRadiusMeters);
    archetypeContext.planetSeed = planetSeed;
    archetypeContext.localSlopeGradient =
        std::max(0.0, static_cast<double>(sample.landformEvaluation.combinedSlopeMagnitude));

    constexpr engine::terrainArchetypes::ArchetypeDebugSettings debugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    const double detailBudgetValue =
        1.0 - simulation::math::evaluateSmoothStep(bandBMinimumDistanceMeters, bandBMaximumHalfExtentMeters,
                                                   horizontalDistanceMeters);
    const engine::terrainArchetypes::RegionalArchetypeWeights regionalWeights =
        engine::terrainArchetypes::evaluateRegionalArchetype(archetypeContext, debugSettings);
    const engine::terrainArchetypes::LocalFeatureArchetypeResult localFeature =
        engine::terrainArchetypes::evaluateLocalFeatureArchetype(
            archetypeContext.worldPositionMeters, archetypeContext, regionalWeights,
            engine::terrainArchetypes::ArchetypeDetailBudget{
                .detailBudget = detailBudgetValue,
                .distanceMeters = horizontalDistanceMeters,
                .bandIndex = 1U,
            },
            debugSettings);

    EvaluatedThreeBandArchetypeNode output{};
    output.opticalProperties = sample.opticalProperties;
    output.opticalProperties.wetness = 0.0f;
    output.opticalProperties.exposedBedrockStrata = 0.0f;
    output.opticalProperties.snowIceCover = 0.0f;

    const auto primaryArchetype = regionalWeights.primaryIdentifier;
    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::Fallback) {
        output.elevationMeters = continuousElevationMeters;
        output.linearAlbedoRgb = engine::terrainArchetypes::fallbackLinearAlbedoRgb;
        output.opticalProperties.roughness = engine::terrainArchetypes::fallbackSurfaceRoughness;
        output.surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin;
        output.isFallbackGrey = true;
        return output;
    }

    output.isFallbackGrey = false;
    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean) {
        const float bulkTemperatureKelvin =
            localFeature.fluid.hasFluid ? localFeature.fluid.fluidTemperatureKelvin
                                        : static_cast<float>(archetypeContext.surfaceTemperatureKelvin);
        output.elevationMeters = continuousElevationMeters;
        output.linearAlbedoRgb = engine::terrainArchetypes::chilledSilicateCrustAlbedoRgb;
        output.opticalProperties.roughness = engine::terrainArchetypes::chilledSilicateCrustRoughness;
        output.surfaceTemperatureKelvin = bulkTemperatureKelvin;
        output.authoritativeMoltenPlate = true;
        return output;
    }

    // LiquidWaterOcean: Band B VolumeChannel emits the solid seabed so TileFluidRenderer renders ocean/sea-ice above.
    const auto& ocean = sample.oceanSurfaceDecomposition;
    output.elevationMeters = ocean.hasWater
                                 ? engine::surfaceExplorer::clampQuantizedSubmergedBedElevationMeters(
                                       ocean.solidBedElevationMeters, ocean.waterSurfaceReferenceElevationMeters,
                                       ocean.waterSurfaceReferenceElevationMeters)
                                 : continuousElevationMeters;
    output.linearAlbedoRgb = localFeature.volume.linearAlbedoRgb;
    output.opticalProperties.roughness = localFeature.volume.roughness;
    output.opticalProperties.wetness = localFeature.volume.wetnessFraction;
    output.surfaceTemperatureKelvin = localFeature.volume.temperatureKelvin;
    return output;
}

[[nodiscard]] inline EvaluatedThreeBandArchetypeNode evaluateBandCArchetypeNode(
    const engine::surfaceExplorer::SurfaceMaterialSample& sample, glm::dvec3 surfaceDirectionUnit,
    double planetRadiusMeters, std::uint64_t planetSeed, double continuousElevationMeters) noexcept {
    engine::terrainArchetypes::WorldArchetypeContext archetypeContext =
        engine::terrainArchetypes::buildWorldArchetypeContextFromSurfaceMaterialSample(
            sample, core::Vector3Double{surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z},
            planetRadiusMeters);
    archetypeContext.planetSeed = planetSeed;

    constexpr engine::terrainArchetypes::ArchetypeDebugSettings debugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    const engine::terrainArchetypes::RegionalArchetypeWeights regionalWeights =
        engine::terrainArchetypes::evaluateRegionalArchetype(archetypeContext, debugSettings);
    const engine::terrainArchetypes::LocalFeatureArchetypeResult localFeature =
        engine::terrainArchetypes::evaluateLocalFeatureArchetype(
            archetypeContext.worldPositionMeters, archetypeContext, regionalWeights,
            engine::terrainArchetypes::ArchetypeDetailBudget{.detailBudget = 0.0, .bandIndex = 2U}, debugSettings);

    EvaluatedThreeBandArchetypeNode output{};
    const auto primaryArchetype = regionalWeights.primaryIdentifier;
    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::Fallback) {
        output.elevationMeters = continuousElevationMeters;
        output.linearAlbedoRgb = engine::terrainArchetypes::fallbackLinearAlbedoRgb;
        output.opticalProperties.roughness = engine::terrainArchetypes::fallbackSurfaceRoughness;
        output.surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin;
        output.isFallbackGrey = true;
        return output;
    }

    output.isFallbackGrey = false;
    if (primaryArchetype == engine::terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean) {
        const float bulkTemperatureKelvin =
            localFeature.fluid.hasFluid ? localFeature.fluid.fluidTemperatureKelvin
                                        : static_cast<float>(archetypeContext.surfaceTemperatureKelvin);
        output.elevationMeters = continuousElevationMeters;
        output.linearAlbedoRgb = engine::terrainArchetypes::chilledSilicateCrustAlbedoRgb;
        output.opticalProperties.roughness = engine::terrainArchetypes::chilledSilicateCrustRoughness;
        output.surfaceTemperatureKelvin = bulkTemperatureKelvin;
        output.authoritativeMoltenPlate = true;
        return output;
    }

    // LiquidWaterOcean distant horizon envelope combining FluidChannel + VolumeChannel for horizon continuity.
    const float seaIceFraction = std::clamp(localFeature.fluid.surfaceIceCoverFraction, 0.0f, 1.0f);
    const auto& ocean = sample.oceanSurfaceDecomposition;
    const double waterSurfaceElevationMeters =
        localFeature.fluid.hasFluid ? localFeature.fluid.fluidSurfaceElevationMeters : continuousElevationMeters;
    const double freeboardMeters = (seaIceFraction > 0.05f && std::isfinite(ocean.seaIceFreeboardDeltaMeters))
                                       ? std::max(0.0, ocean.seaIceFreeboardDeltaMeters)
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

} // namespace derivean::render::world::detail
