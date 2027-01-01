#pragma once

#include "sparse-sdf/fn/PackSparseSdfGpuSchemas.hpp"
#include "sparse-sdf/schema/GpuColumnStratigraphyRecord.hpp"
#include "specimen/constant/CatalogMatterOpticsTable.hpp"
#include "specimen/constant/CatalogSpecimenTable.hpp"
#include "specimen/schema/CatalogSpecimenGeologicalUniforms.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeGeometryContributions.hpp"
#include "terrain-archetypes/schema/ArchetypeGeometryContributions.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"
#include "turntable/schema/CatalogLightingState.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::catalog {

struct CatalogSpecimenGeologicalPayload {
    CatalogSpecimenGeologicalUniforms uniforms{};
    terrain::sparseSdf::GpuColumnStratigraphyRecord stratigraphy{};
    engine::terrainArchetypes::ArchetypeGeometryContributions geometryContributions{};
};

namespace detail {

inline void appendStratigraphyHorizon(engine::terrainArchetypes::SharedColumnHorizonProfile& profile,
                                      double topDepthMeters, double thicknessMeters, float hardness, float brittleness,
                                      glm::vec3 linearAlbedoRgb, float roughness, std::uint8_t matterClass,
                                      float unconformitySharpness = 0.65f) noexcept {
    if (profile.horizonCount >= profile.horizons.size()) {
        return;
    }
    const std::uint32_t index = profile.horizonCount++;
    profile.horizons[index] = engine::terrainArchetypes::PreparedGeologicalHorizon{
        .horizonTopDepthMeters = topDepthMeters,
        .thicknessMeters = thicknessMeters,
        .hardness = hardness,
        .brittleness = brittleness,
        .linearAlbedoRgb = linearAlbedoRgb,
        .roughness = roughness,
        .matterClass = matterClass,
        .sourceHorizonIndex = static_cast<std::uint8_t>(index),
        .basalUnconformitySharpness = unconformitySharpness,
    };
}

[[nodiscard]] inline engine::terrainArchetypes::SharedColumnHorizonProfile
buildStratifiedSedimentaryProfile() noexcept {
    using namespace engine::surfaceExplorer;
    engine::terrainArchetypes::SharedColumnHorizonProfile profile{};
    appendStratigraphyHorizon(profile, 0.0, 3.2, 0.84f, 0.74f, {0.58f, 0.49f, 0.36f}, 0.82f,
                              surfaceMatterClassCarbonateLimestone, 0.24f);
    appendStratigraphyHorizon(profile, 3.2, 2.6, 0.32f, 0.40f, {0.31f, 0.19f, 0.15f}, 0.86f,
                              surfaceMatterClassShaleFine, 0.22f);
    appendStratigraphyHorizon(profile, 5.8, 3.6, 0.82f, 0.74f, {0.46f, 0.26f, 0.15f}, 0.85f,
                              surfaceMatterClassSandstoneSedimentary, 0.24f);
    appendStratigraphyHorizon(profile, 9.4, 2.4, 0.30f, 0.38f, {0.26f, 0.17f, 0.14f}, 0.86f,
                              surfaceMatterClassShaleFine, 0.22f);
    appendStratigraphyHorizon(profile, 11.8, 3.8, 0.82f, 0.74f, {0.54f, 0.41f, 0.27f}, 0.84f,
                              surfaceMatterClassSandstoneSedimentary, 0.24f);
    appendStratigraphyHorizon(profile, 15.6, 2.6, 0.34f, 0.40f, {0.34f, 0.21f, 0.16f}, 0.85f,
                              surfaceMatterClassShaleFine, 0.22f);
    appendStratigraphyHorizon(profile, 18.2, 6.0, 0.80f, 0.72f, {0.43f, 0.25f, 0.15f}, 0.84f,
                              surfaceMatterClassSandstoneSedimentary, 0.24f);
    return profile;
}

[[nodiscard]] inline engine::terrainArchetypes::SharedColumnHorizonProfile buildUniformMatterProfile(
    std::uint32_t matterClass, float hardness, float brittleness) noexcept {
    const CatalogMatterOpticalDefaults optics = lookupCatalogMatterOpticalDefaults(matterClass);
    engine::terrainArchetypes::SharedColumnHorizonProfile profile{};
    const std::uint32_t clampedMatterClass =
        std::min<std::uint32_t>(matterClass, engine::surfaceExplorer::surfaceMatterClassCount - 1U);
    appendStratigraphyHorizon(profile, 0.0, 48.0, hardness, brittleness, optics.primaryLinearAlbedoRgb,
                              optics.primaryRoughness, static_cast<std::uint8_t>(clampedMatterClass), 0.50f);
    return profile;
}

inline void clearSurficialCover(engine::terrainArchetypes::GeologicalStackRecipe& recipe) noexcept {
    recipe.embeddedMegablockWeight = 0.0;
    recipe.soilMantleCapThicknessMeters = 0.0;
    recipe.snowAccumulationThicknessMeters = 0.0;
}

} // namespace detail

[[nodiscard]] inline CatalogSpecimenGeologicalPayload buildCatalogSpecimenGeologicalPayload(
    CatalogSpecimenKind kind, const CatalogLightingState& lighting,
    std::optional<std::uint32_t> matterClassOverride = std::nullopt) noexcept {
    using namespace engine::terrainArchetypes;
    using namespace terrain::sparseSdf;

    const CatalogSpecimenDescriptor& specimen = lookupCatalogSpecimen(kind);
    const std::uint32_t activeMatterClass =
        matterClassOverride
            ? std::min<std::uint32_t>(*matterClassOverride, engine::surfaceExplorer::surfaceMatterClassCount - 1U)
            : specimen.defaultMatterClass;
    const CatalogMatterOpticalDefaults activeOptics = lookupCatalogMatterOpticalDefaults(activeMatterClass);

    SparseSdfGridUniforms grid{};
    grid.anchorWorldWholeMetersAndSeedLow = {0, 0, 0, 104729};
    grid.chartEastWorldAndRadius = {1.0f, 0.0f, 0.0f, 6'371'000.0f};
    grid.chartUpWorldAndBandACutout = {0.0f, 1.0f, 0.0f, 140.0f};
    grid.chartSouthWorldAndBandAOuter = {0.0f, 0.0f, 1.0f, 150.0f};
    grid.activeBrickVerticalBoundsAndLapseRate = {-64.0f, 64.0f, 1.0f, 0.0f};

    const float clampedWetness = std::clamp(lighting.surfaceWetness, 0.0f, 1.0f);
    GpuColumnContextCell columnContext{};
    columnContext.elevationAndWater = {0.0f, 0.0f, -100.0f, 0.55f};
    columnContext.axesChartVectors = {0.8660254f, 0.5f, 0.65f, 0.25f};
    columnContext.tectonicAndClimate = {0.35f, 0.72f, 288.15f, 0.70f};
    columnContext.surficialThicknesses = {0.0f, 0.0f, 0.0f, clampedWetness};
    columnContext.gatesAndExposure = {0.0f, 1.0f, 1.0f, 0.88f};
    columnContext.fallbackOptics = {activeOptics.primaryLinearAlbedoRgb, activeOptics.primaryRoughness};
    columnContext.fluidWetness = clampedWetness;
    columnContext.strataPhasePrimary = 0.42f;
    columnContext.packedMetadata = packColumnFallbackMatterClassBits(activeMatterClass);

    GeologicalStackRecipe recipe = jointedBlockyBedrockRecipe;
    SharedColumnHorizonProfile profile = detail::buildUniformMatterProfile(activeMatterClass, 0.72f, 0.68f);

    switch (kind) {
    case CatalogSpecimenKind::SandstonePillarTower:
        recipe = jointedBlockyBedrockRecipe;
        recipe.stratigraphicReferenceTopOffsetMeters = 20.5;
        recipe.subStrataScaleMeters = 2.8;
        recipe.softLayerRecessDepthMeters = 0.62;
        recipe.hardLedgeProtrusionMeters = 0.32;
        recipe.primaryJointSpacingMeters = 4.8;
        recipe.secondaryJointSpacingMeters = 6.4;
        recipe.fractureApertureMeters = 0.26;
        recipe.facetedPolyhedralBlockWeight = 0.46;
        recipe.facetedPolyhedralBlockScaleMeters = 3.8;
        recipe.talusDepositThicknessMeters = 1.1;
        detail::clearSurficialCover(recipe);
        columnContext.macroCoupling = {0.0f, 0.16f, 0.0f, 0.0f};
        profile = detail::buildStratifiedSedimentaryProfile();
        break;
    case CatalogSpecimenKind::PrismaticColumnCluster:
        recipe = foldedThrustBedrockRecipe;
        recipe.stratigraphicReferenceTopOffsetMeters = 18.0;
        recipe.foldAmplitudeMeters = 0.0;
        recipe.faultSpacingMeters = 0.0;
        recipe.faultThrowMeters = 0.0;
        recipe.domainWarpMacroAmplitudeMeters = 0.0;
        recipe.domainWarpMesoAmplitudeMeters = 0.0;
        recipe.domainWarpMicroAmplitudeMeters = 0.0;
        recipe.softLayerRecessDepthMeters = 0.0;
        recipe.hardLedgeProtrusionMeters = 0.0;
        recipe.conjugateJointSetCount = 0U;
        recipe.fractureApertureMeters = 0.0;
        recipe.facetedPolyhedralBlockWeight = 0.0;
        recipe.columnarCoolingJointWeight = 1.0;
        recipe.columnarCoolingCellRadiusMeters = 0.56;
        recipe.columnarCoolingFanTiltStrength = 0.42;
        recipe.columnarStepFractureSpacingMeters = 1.24;
        recipe.sharpEdgeBevelMeters = 0.032;
        recipe.talusDepositThicknessMeters = 0.0;
        detail::clearSurficialCover(recipe);
        grid.anchorWorldWholeMetersAndSeedLow = {4, 0, -3, 314159};
        columnContext.macroCoupling = {0.0f, 0.0f, 0.0f, 0.0f};
        break;
    case CatalogSpecimenKind::StratifiedCanyonWall:
        recipe = stratifiedEscarpmentRecipe;
        recipe.stratigraphicReferenceTopOffsetMeters = 19.2;
        recipe.beddingTiltDegrees = 3.5;
        recipe.subStrataScaleMeters = 2.6;
        recipe.softLayerRecessDepthMeters = 0.78;
        recipe.hardLedgeProtrusionMeters = 0.36;
        recipe.primaryJointSpacingMeters = 9.5;
        recipe.secondaryJointSpacingMeters = 13.0;
        recipe.fractureApertureMeters = 0.22;
        recipe.facetedPolyhedralBlockWeight = 0.44;
        recipe.facetedPolyhedralBlockScaleMeters = 4.5;
        recipe.talusDepositThicknessMeters = 1.45;
        detail::clearSurficialCover(recipe);
        columnContext.macroCoupling = {0.0f, 0.24f, 0.0f, 0.0f};
        profile = detail::buildStratifiedSedimentaryProfile();
        break;
    case CatalogSpecimenKind::RockyRidgeArch:
        recipe = jointedBlockyBedrockRecipe;
        recipe.stratigraphicReferenceTopOffsetMeters = 20.8;
        recipe.beddingTiltDegrees = 4.0;
        recipe.subStrataScaleMeters = 2.8;
        recipe.softLayerRecessDepthMeters = 0.56;
        recipe.hardLedgeProtrusionMeters = 0.28;
        recipe.basalArchApertureHeightMeters = 0.0;
        recipe.basalArchSpanWidthMeters = 0.0;
        recipe.primaryJointSpacingMeters = 5.4;
        recipe.secondaryJointSpacingMeters = 7.8;
        recipe.fractureApertureMeters = 0.26;
        recipe.facetedPolyhedralBlockWeight = 0.48;
        recipe.facetedPolyhedralBlockScaleMeters = 4.0;
        recipe.talusDepositThicknessMeters = 0.85;
        detail::clearSurficialCover(recipe);
        columnContext.axesChartVectors = {1.0f, 0.0f, 0.5f, 0.35f};
        columnContext.macroCoupling = {0.0f, 0.14f, 0.0f, 0.0f};
        profile = detail::buildStratifiedSedimentaryProfile();
        break;
    case CatalogSpecimenKind::FracturedMaterialBlock:
    case CatalogSpecimenKind::MaterialMetamorphicGneiss:
    case CatalogSpecimenKind::MaterialCarbonaceousCoal:
        recipe = jointedBlockyBedrockRecipe;
        recipe.stratigraphicReferenceTopOffsetMeters = 4.4;
        recipe.beddingTiltDegrees = 6.0;
        recipe.subStrataScaleMeters = 0.95;
        recipe.conjugateJointSetCount = 3U;
        recipe.primaryJointSpacingMeters = 1.55;
        recipe.secondaryJointSpacingMeters = 1.95;
        recipe.jointDipAngleDegrees = 76.0;
        recipe.fractureApertureMeters = 0.14;
        recipe.brittleBreakupThreshold = 0.25;
        recipe.sharpEdgeBevelMeters = 0.025;
        recipe.facetedPolyhedralBlockWeight = 0.0;
        recipe.talusDepositThicknessMeters = 0.0;
        detail::clearSurficialCover(recipe);
        break;
    case CatalogSpecimenKind::FacetedCliffBlock:
        recipe = foldedThrustBedrockRecipe;
        recipe.stratigraphicReferenceTopOffsetMeters = 8.0;
        recipe.facetedPolyhedralBlockWeight = 1.0;
        recipe.facetedPolyhedralBlockScaleMeters = 2.8;
        recipe.sharpEdgeBevelMeters = 0.035;
        recipe.talusDepositThicknessMeters = 0.0;
        detail::clearSurficialCover(recipe);
        break;
    default:
        recipe.stratigraphicReferenceTopOffsetMeters = 6.0;
        recipe.talusDepositThicknessMeters = 0.0;
        detail::clearSurficialCover(recipe);
        break;
    }

    return CatalogSpecimenGeologicalPayload{
        .uniforms = {grid, columnContext, packGpuGeologicalStackRecipe(recipe)},
        .stratigraphy = packGpuColumnStratigraphyRecord(profile),
        .geometryContributions = evaluateArchetypeGeometryContributions(recipe),
    };
}

} // namespace derivean::catalog
