#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool areGeologicalFieldSamplesBitwiseEqual(
    const terrainArchetypes::GeologicalFieldSample& firstSample,
    const terrainArchetypes::GeologicalFieldSample& secondSample) noexcept {
    const auto doublesEqualBits = [](double firstValue, double secondValue) noexcept {
        return std::bit_cast<std::uint64_t>(firstValue) == std::bit_cast<std::uint64_t>(secondValue);
    };
    const auto floatsEqualBits = [](float firstValue, float secondValue) noexcept {
        return std::bit_cast<std::uint32_t>(firstValue) == std::bit_cast<std::uint32_t>(secondValue);
    };
    return firstSample == secondSample &&
           doublesEqualBits(firstSample.signedDistanceMeters, secondSample.signedDistanceMeters) &&
           doublesEqualBits(firstSample.stratigraphicHeightMeters, secondSample.stratigraphicHeightMeters) &&
           floatsEqualBits(firstSample.layerHardness, secondSample.layerHardness) &&
           floatsEqualBits(firstSample.layerBrittleness, secondSample.layerBrittleness) &&
           floatsEqualBits(firstSample.fractureProximity, secondSample.fractureProximity) &&
           floatsEqualBits(firstSample.mantleCoverWeight, secondSample.mantleCoverWeight) &&
           floatsEqualBits(firstSample.secondaryMatterBlend, secondSample.secondaryMatterBlend) &&
           floatsEqualBits(firstSample.linearAlbedoRgb.r, secondSample.linearAlbedoRgb.r) &&
           floatsEqualBits(firstSample.linearAlbedoRgb.g, secondSample.linearAlbedoRgb.g) &&
           floatsEqualBits(firstSample.linearAlbedoRgb.b, secondSample.linearAlbedoRgb.b) &&
           floatsEqualBits(firstSample.roughness, secondSample.roughness) &&
           floatsEqualBits(firstSample.wetness, secondSample.wetness) &&
           floatsEqualBits(firstSample.stratigraphicBandPhase, secondSample.stratigraphicBandPhase) &&
           floatsEqualBits(firstSample.temperatureKelvin, secondSample.temperatureKelvin);
}

[[nodiscard]] inline bool isGeologicalFieldSampleFiniteAndBounded(
    const terrainArchetypes::GeologicalFieldSample& sample) noexcept {
    return std::isfinite(sample.signedDistanceMeters) && std::isfinite(sample.stratigraphicHeightMeters) &&
           std::isfinite(sample.layerHardness) && sample.layerHardness >= 0.0f && sample.layerHardness <= 1.0f &&
           std::isfinite(sample.layerBrittleness) && sample.layerBrittleness >= 0.0f &&
           sample.layerBrittleness <= 1.0f && std::isfinite(sample.fractureProximity) &&
           sample.fractureProximity >= 0.0f && sample.fractureProximity <= 1.0f &&
           std::isfinite(sample.mantleCoverWeight) && sample.mantleCoverWeight >= 0.0f &&
           sample.mantleCoverWeight <= 1.0f && std::isfinite(sample.linearAlbedoRgb.r) &&
           std::isfinite(sample.linearAlbedoRgb.g) && std::isfinite(sample.linearAlbedoRgb.b) &&
           std::isfinite(sample.roughness) && std::isfinite(sample.wetness) &&
           std::isfinite(sample.stratigraphicBandPhase) && std::isfinite(sample.temperatureKelvin);
}

[[nodiscard]] inline terrainArchetypes::OwnedGeologicalColumnStack makeStratifiedOverhangColumnFixture() noexcept {
    using namespace terrainArchetypes;
    OwnedGeologicalColumnStack owned{};
    PreparedGeologicalColumnStack& column = owned.columnStack;
    column.radialUpUnit = core::Vector3Double{0.0, 1.0, 0.0};
    column.strikeAxisUnit = core::Vector3Double{0.0, 0.0, 1.0};
    column.dipAxisUnit = core::Vector3Double{1.0, 0.0, 0.0};
    column.planetRadiusMeters = defaultPlanetRadiusMeters;
    column.baseMacroElevationMeters = 100.0;
    column.surfaceTemperatureKelvin = 292.0f;
    column.localSlopeGradient = 1.0f;
    column.planetSeed = 1337U;
    owned.horizonProfile.horizonCount = 3U;
    owned.horizonProfile.horizons[0U] = PreparedGeologicalHorizon{
        .horizonTopDepthMeters = 0.0,
        .thicknessMeters = 6.0,
        .hardness = 0.94f,
        .brittleness = 0.85f,
        .linearAlbedoRgb = glm::vec3{0.44f, 0.25f, 0.16f},
        .roughness = 0.84f,
        .matterClass = surfaceVolumetricTerrain::volumetricMatterSandstoneSedimentary,
        .sourceHorizonIndex = 2U,
        .basalUnconformitySharpness = 0.90f,
    };
    owned.horizonProfile.horizons[1U] = PreparedGeologicalHorizon{
        .horizonTopDepthMeters = 6.0,
        .thicknessMeters = 8.0,
        .hardness = 0.12f,
        .brittleness = 0.14f,
        .linearAlbedoRgb = glm::vec3{0.24f, 0.20f, 0.18f},
        .roughness = 0.88f,
        .matterClass = surfaceVolumetricTerrain::volumetricMatterShaleFine,
        .sourceHorizonIndex = 1U,
        .basalUnconformitySharpness = 0.85f,
    };
    owned.horizonProfile.horizons[2U] = PreparedGeologicalHorizon{
        .horizonTopDepthMeters = 14.0,
        .thicknessMeters = 2'000.0,
        .hardness = 0.88f,
        .brittleness = 0.80f,
        .linearAlbedoRgb = glm::vec3{0.26f, 0.27f, 0.29f},
        .roughness = 0.72f,
        .matterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite,
        .sourceHorizonIndex = 0U,
        .basalUnconformitySharpness = 0.90f,
    };
    column.horizonProfile = &owned.horizonProfile;
    return owned;
}

[[nodiscard]] inline terrainArchetypes::OwnedGeologicalColumnStack makeUniformCompetenceColumnFixture(
    float hardness, float brittleness) noexcept {
    terrainArchetypes::OwnedGeologicalColumnStack owned = makeStratifiedOverhangColumnFixture();
    owned.horizonProfile.horizonCount = 1U;
    owned.horizonProfile.horizons[0U].horizonTopDepthMeters = 0.0;
    owned.horizonProfile.horizons[0U].thicknessMeters = 2'000.0;
    owned.horizonProfile.horizons[0U].hardness = hardness;
    owned.horizonProfile.horizons[0U].brittleness = brittleness;
    return owned;
}

[[nodiscard]] inline core::Vector3Double makeColumnLocalWorldPosition(
    const terrainArchetypes::PreparedGeologicalColumnStack& column, double strikeMeters, double elevationOffsetMeters,
    double dipMeters) noexcept {
    const double radialDistanceMeters =
        column.planetRadiusMeters + column.baseMacroElevationMeters + elevationOffsetMeters;
    return core::addVectors(core::addVectors(core::scaleVector(column.radialUpUnit, radialDistanceMeters),
                                             core::scaleVector(column.strikeAxisUnit, strikeMeters)),
                            core::scaleVector(column.dipAxisUnit, dipMeters));
}

} // namespace derivean::engine::test::detail
