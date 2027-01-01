#pragma once

#include "specimen/constant/CatalogSpecimenTable.hpp"
#include "specimen/fn/CatalogSpecimenRecipes.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "turntable/fn/CatalogCameraMath.hpp"
#include "turntable/fn/CatalogLightingMath.hpp"
#include "turntable/schema/CatalogTurntableFrameUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <optional>

namespace derivean::catalog {

[[nodiscard]] inline CatalogTurntableFrameUniforms packCatalogTurntableFrameUniforms(
    CatalogSpecimenKind specimenKind, const CatalogCameraState& camera, const CatalogLightingState& lighting,
    float viewportOriginX, float viewportOriginY, float viewportWidthPixels, float viewportHeightPixels,
    const engine::terrainArchetypes::ArchetypeGeometryContributions* geometryContributions = nullptr,
    std::optional<std::uint32_t> matterClassOverride = std::nullopt) noexcept {
    const CatalogSpecimenDescriptor& specimen = lookupCatalogSpecimen(specimenKind);
    const CatalogCameraBasis cameraBasis = computeCatalogCameraBasis(camera);
    const CatalogStudioLightingRig lightingRig = evaluateCatalogStudioLightingRig(lighting);

    const float safeWidth = std::max(viewportWidthPixels, 1.0f);
    const float safeHeight = std::max(viewportHeightPixels, 1.0f);
    const float aspectRatio = safeWidth / safeHeight;
    const float verticalHalfTangent = std::tan(0.5f * camera.verticalFieldOfViewRadians);

    const std::uint32_t activeMatterClass =
        matterClassOverride
            ? std::min<std::uint32_t>(*matterClassOverride, engine::surfaceExplorer::surfaceMatterClassCount - 1U)
            : specimen.defaultMatterClass;
    const CatalogMatterOpticalDefaults activeOptics = lookupCatalogMatterOpticalDefaults(activeMatterClass);

    const std::uint32_t volumeMode = [&]() noexcept -> std::uint32_t {
        const bool usesPrismaticMeshlets =
            (geometryContributions != nullptr && geometryContributions->meshletContribution.enabled &&
             geometryContributions->meshletContribution.mechanismKind ==
                 engine::terrainArchetypes::ProceduralMeshletMechanismKind::PrismaticCoolingColumns) ||
            specimenKind == CatalogSpecimenKind::PrismaticColumnCluster;
        if (usesPrismaticMeshlets) {
            return 2U;
        }
        if (specimen.usesVolumeStackLandform) {
            return 1U;
        }
        return 0U;
    }();

    const std::uint32_t gpuSpecimenShapeKind = [&]() noexcept -> std::uint32_t {
        switch (specimenKind) {
        case CatalogSpecimenKind::MaterialMetamorphicGneiss:
        case CatalogSpecimenKind::MaterialCarbonaceousCoal:
            return static_cast<std::uint32_t>(CatalogSpecimenKind::FracturedMaterialBlock);
        case CatalogSpecimenKind::MaterialIronHematite:
        case CatalogSpecimenKind::MaterialCopperSulfide:
        case CatalogSpecimenKind::MaterialNativeMetalVein:
            return static_cast<std::uint32_t>(CatalogSpecimenKind::MaterialSphere);
        case CatalogSpecimenKind::MaterialRiverCobble:
            return static_cast<std::uint32_t>(CatalogSpecimenKind::MaterialSlab);
        default:
            return static_cast<std::uint32_t>(specimenKind);
        }
    }();

    return CatalogTurntableFrameUniforms{
        .cameraOriginAndVerticalHalfTangent = {cameraBasis.originMeters, verticalHalfTangent},
        .cameraForwardAndExposureScale = {cameraBasis.forwardUnit, lighting.cameraExposureScale},
        .cameraRightScaledAndAspectRatio = {cameraBasis.rightUnit * (verticalHalfTangent * aspectRatio), aspectRatio},
        .cameraUpScaledAndViewportHeightPixels = {cameraBasis.upUnit * verticalHalfTangent, safeHeight},
        .sunDirectionAndElevationSine = {lightingRig.sunDirectionUnit, lightingRig.sunElevationSine},
        .sunIrradianceOverPiAndWetness = {lightingRig.sunIrradianceOverPi,
                                          std::clamp(lighting.surfaceWetness, 0.0f, 1.0f)},
        .skyZenithIrradianceAndPlinthRadius = {lightingRig.skyZenithIrradiance, specimen.plinthRadiusMeters},
        .skyHorizonIrradianceAndPlinthGridSpacing = {lightingRig.skyHorizonIrradiance,
                                                     specimen.plinthGridSpacingMeters},
        .groundBounceIrradianceAndClayGeometryMode = {lightingRig.groundBounceIrradiance,
                                                      lighting.clayGeometryMode ? 1.0f : 0.0f},
        .specimenHalfExtentsAndDetailScale = {specimen.boundingBoxHalfExtentsMeters, 1.0f},
        .specimenCenterOffsetAndBaseElevation = {0.0f, specimen.boundingBoxHalfExtentsMeters.y, 0.0f, 0.0f},
        .overrideLinearAlbedoAndRoughness = {activeOptics.primaryLinearAlbedoRgb, activeOptics.primaryRoughness},
        .specimenConfiguration =
            {
                gpuSpecimenShapeKind,
                activeMatterClass,
                0U,
                volumeMode,
            },
        .surfaceGrid = {0U, 0U, static_cast<std::uint32_t>(engine::surfaceExplorer::surfaceCellsPerMeter), 0U},
        .weatheringAndHazeParameters = {1.0f, 1.0f, 0.0f, 0.0f},
        .viewportOriginAndSizePixels = {viewportOriginX, viewportOriginY, safeWidth, safeHeight},
    };
}

} // namespace derivean::catalog
