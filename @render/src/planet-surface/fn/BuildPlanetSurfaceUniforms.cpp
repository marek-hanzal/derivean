#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "eclipse-light/fn/ComputePlanetaryUmbralRefraction.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/EvaluateLunarIllumination.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>

namespace derivean::render::world {

PlanetSurfaceUniforms buildPlanetSurfaceUniforms(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                 const engine::surfaceExplorer::SurfaceExplorerView& view,
                                                 const glm::dvec3& viewUp, double radiusMeters, float aspectRatio,
                                                 float verticalFieldOfView, const SpaceSkyLayout& skyLayout,
                                                 const PlanetSurfaceDrawOptions& options,
                                                 float cameraExposureScale) noexcept {
    using namespace engine::surfaceExplorer;
    const glm::dvec3 sun(skyLayout.sunDirectionAndIrradianceScale);
    const glm::vec3 localSun(
        glm::dvec3{glm::dot(sun, explorer.east), glm::dot(sun, explorer.up), glm::dot(sun, explorer.south)});
    const float farPlaneMeters = 4.0f * static_cast<float>(outerSurfaceChartExtentMeters);
    const auto projection = engine::camera::computeReversedZProjectionMatrix(
        verticalFieldOfView, aspectRatio, planetSurfaceCameraNearPlaneMeters, farPlaneMeters);
    const glm::dvec3 localObserverFromCenter = view.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0};
    const float solarAngularRadiusRadians = std::asin(std::clamp(skyLayout.solarDiscAndEclipseModes.x, 0.0f, 1.0f));

    PlanetSurfaceUniforms surface{
        .viewProjection = projection * glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(viewUp)),
        .eyeMetersAndRadius = {glm::vec3(view.eyeMeters), static_cast<float>(radiusMeters)},
        .localSunAndCellsPerSide = {localSun, static_cast<float>(cellsPerSurfaceChunkSide)},
        .solarIrradianceAndLightingOptions =
            {
                skyLayout.sunDirectionAndIrradianceScale.w,
                static_cast<float>(std::isfinite(options.liveSurfaceElapsedSeconds)
                                       ? std::max(0.0, options.liveSurfaceElapsedSeconds)
                                       : 0.0),
                options.surfaceAtmosphericPressureScale,
                options.atmosphericScaleHeightMeters,
            },
        .localObserverAndSolarRadiusRadians = {glm::vec3(localObserverFromCenter), solarAngularRadiusRadians},
        .surfaceGrid = {explorer.surfaceGridOriginCells, static_cast<std::uint32_t>(surfaceCellsPerMeter), 0U},
    };
    if (skyLayout.eclipseGeometry.sunCenterAndRadius.w > 0.0f) {
        const auto localSphere = [&explorer](glm::vec4 worldSphere) {
            const glm::dvec3 point(worldSphere);
            return glm::vec4(glm::dvec4{glm::dot(point, explorer.east), glm::dot(point, explorer.up),
                                        glm::dot(point, explorer.south), worldSphere.w});
        };
        surface.localEclipseGeometry = {localSphere(skyLayout.eclipseGeometry.sunCenterAndRadius),
                                        localSphere(skyLayout.eclipseGeometry.moonCenterAndRadius)};
    }
    surface.regionalGeometry.y = skyLayout.solarDiscAndEclipseModes.w > 0.5f ? 1U : 0U;
    surface.regionalGeometry.w = options.clayGeometryMode ? 1U : 0U;
    const SurfaceFlashlightBeam flashlightBeam = readSurfaceFlashlightBeam(options.flashlightMode);
    surface.flashlightOriginOffsetAndRangeMeters = {glm::vec3(view.right * 0.16 - viewUp * 0.14),
                                                    flashlightBeam.rangeMeters};
    surface.flashlightDirectionAndPower = {glm::vec3(view.look), flashlightBeam.power};
    surface.flashlightConeAndReferenceDistance = {
        flashlightBeam.innerCosine,
        flashlightBeam.outerCosine,
        flashlightBeam.referenceDistanceMeters,
        0.0f,
    };
    surface.cameraExposureScale = cameraExposureScale;
    surface.maximumPlanetaryReliefMeters = 32000.0f;
    const LocalLunarIlluminationState lunarIllumination =
        evaluateLocalLunarIllumination(skyLayout, explorer, options.surfaceAtmosphericPressureScale);
    surface.localMoonDirectionAndIrradianceScale = lunarIllumination.directionAndIrradianceScale;
    const glm::dvec3 cascadeAnchorSurfacePoint = projectSurfaceChart(explorer.chartMeters, radiusMeters);
    surface.cascadeAnchorSurfacePointAndReserved = {
        glm::vec3(cascadeAnchorSurfacePoint),
        lunarIllumination.eclipseUmbraDepth,
    };
    surface.atmosphericOptics =
        resolveAtmosphericOpticalUniforms(options.surfaceAtmosphericPressureScale, options.atmosphericOptics);
    const double sanitizedAltitudeMeters =
        (std::isfinite(explorer.altitudeMeters) && explorer.altitudeMeters > 0.0)
            ? std::min(explorer.altitudeMeters, 0.5 * static_cast<double>(outerSurfaceChartExtentMeters))
            : 0.0;
    surface.chartEastWorldAndReserved = {glm::vec3(explorer.east), static_cast<float>(explorer.chartMeters.x)};
    surface.chartUpWorldAndReserved = {glm::vec3(explorer.up), static_cast<float>(sanitizedAltitudeMeters)};
    surface.chartSouthWorldAndReserved = {glm::vec3(explorer.south), static_cast<float>(explorer.chartMeters.y)};
    surface.surfaceThermalCycleOffsetsKelvin = options.surfaceThermalCycleOffsetsKelvin;
    surface.surfaceThermalCycleCryosphere = options.surfaceThermalCycleCryosphere;
    surface.localWindAndShelterParameters = options.localWindAndShelterParameters;
    return surface;
}

PlanetaryReliefElevationBounds evaluatePlanetaryReliefElevationBounds(
    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    PlanetaryReliefElevationBounds bounds{};
    if (relief == nullptr) {
        return bounds;
    }
    const double referenceElevationMeters =
        engine::surfaceExplorer::surfaceVoxelColumnElevationMeters(relief->reference);
    bounds.lowestElevationMeters = referenceElevationMeters;
    bounds.highestElevationMeters = referenceElevationMeters;
    if (engine::surfaceExplorer::hasSurfaceGap(relief->reference)) {
        bounds.lowestElevationMeters =
            std::min(bounds.lowestElevationMeters,
                     relief->reference.floorLayer * engine::surfaceExplorer::surfaceVoxelHeightMeters);
    }
    if (relief->planetaryCells && engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        const auto& planetary = *relief->planetaryCells;
        const bool hasRegionalMargins = planetary.hasImpactCraters;
        const bool hasActiveLandforms =
            planetary.processFields.valid && planetary.processFields.hasActiveMultiscaleLandforms;
        const double lowerMarginMeters =
            (hasRegionalMargins ? 4'000.0 : 0.0) + (hasActiveLandforms ? 1'250.0 : 0.0) +
            ((!hasRegionalMargins && !hasActiveLandforms && planetary.hasSolidifiedBasaltCrust) ? 12.0 : 0.0);
        const double upperMarginMeters = (hasRegionalMargins ? 2'500.0 : 0.0) + (hasActiveLandforms ? 1'800.0 : 0.0);
        bounds.lowestElevationMeters =
            std::min(bounds.lowestElevationMeters,
                     planetary.minimumTopLayer * engine::surfaceExplorer::surfaceVoxelHeightMeters - lowerMarginMeters);
        bounds.highestElevationMeters =
            std::max(bounds.highestElevationMeters,
                     planetary.maximumTopLayer * engine::surfaceExplorer::surfaceVoxelHeightMeters + upperMarginMeters);
    }
    if (relief->localFlow && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) {
        bounds.lowestElevationMeters =
            std::min(bounds.lowestElevationMeters, relief->localFlow->minimumElevationMeters - 1.0);
    }
    return bounds;
}

PlanetSurfaceSkyUniforms buildPlanetSurfaceSkyUniforms(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& viewUp, double radiusMeters, float tangentHalfAngle, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const PlanetSurfaceDrawOptions& options, float cameraExposureScale,
    const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetaryReliefElevationBounds* precomputedReliefBounds) noexcept {
    const glm::dvec3 localObserverFromCenter = view.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0};
    // Track the lowest authoritative terrain elevation so sub-datum ocean basins and craters on the horizon never
    // trigger premature mean-radius sky clipping above the actual terrain silhouette.
    const PlanetaryReliefElevationBounds reliefBounds =
        precomputedReliefBounds != nullptr ? *precomputedReliefBounds : evaluatePlanetaryReliefElevationBounds(relief);
    const double minimumTerrainElevationMeters = std::min(0.0, reliefBounds.lowestElevationMeters);
    const double safeRadiusMeters = std::max(radiusMeters, 1.0);
    const double minimumSurfaceOccluderRadiusMeters = std::clamp(
        safeRadiusMeters + minimumTerrainElevationMeters - (relief != nullptr ? 250.0 : 0.0), 1.0, safeRadiusMeters);
    const LocalLunarIlluminationState lunarIllumination =
        evaluateLocalLunarIllumination(skyLayout, explorer, options.surfaceAtmosphericPressureScale);
    const AtmosphericOpticalUniforms resolvedOptics =
        resolveAtmosphericOpticalUniforms(options.surfaceAtmosphericPressureScale, options.atmosphericOptics);
    SpaceSkyLayout resolvedSkyLayout = skyLayout;
    resolvedSkyLayout.planetaryUmbralRefraction = computePlanetaryUmbralRefraction(
        static_cast<double>(options.surfaceAtmosphericPressureScale),
        static_cast<double>(options.atmosphericScaleHeightMeters), safeRadiusMeters, resolvedOptics);
    return PlanetSurfaceSkyUniforms{
        .worldLookAndExposure = {glm::vec3(engine::surfaceExplorer::surfaceDirectionToWorld(explorer, view.look)),
                                 cameraExposureScale},
        .worldRight = {glm::vec3(engine::surfaceExplorer::surfaceDirectionToWorld(explorer, view.right)) *
                           tangentHalfAngle * aspectRatio,
                       lunarIllumination.directionAndIrradianceScale.w},
        .worldUp = {glm::vec3(engine::surfaceExplorer::surfaceDirectionToWorld(explorer, viewUp)) * tangentHalfAngle,
                    lunarIllumination.eclipseUmbraDepth},
        .observerPositionMeters = {glm::vec3(engine::surfaceExplorer::surfaceDirectionToWorld(explorer,
                                                                                              localObserverFromCenter)),
                                   static_cast<float>(minimumSurfaceOccluderRadiusMeters)},
        .atmosphericShellParameters = {options.surfaceAtmosphericPressureScale, options.atmosphericScaleHeightMeters,
                                       static_cast<float>(radiusMeters), 0.0f},
        .layout = resolvedSkyLayout,
        .atmosphericOptics = resolvedOptics,
    };
}

PlanetSurfaceUniforms withAmbientMoltenSkinUniforms(PlanetSurfaceUniforms uniforms,
                                                    const engine::surfaceExplorer::SurfaceRelief* relief,
                                                    CachedAmbientMoltenSkinScan* scanCache) noexcept {
    if (relief != nullptr && relief->localFlow && relief->localFlow->useUniformAmbientShaderCooling &&
        engine::surfaceExplorer::hasValidAmbientMoltenSkinParameters(*relief->localFlow)) {
        const auto& localFlow = *relief->localFlow;
        if (localFlow.ambientOnly && relief->planetaryCells &&
            !relief->planetaryCells->cellSurfaceTemperaturesKelvin.empty()) {
            const double solidusTemperatureKelvin = localFlow.ambientSkinSolidusKelvin;
            const std::size_t cellCount = relief->planetaryCells->cellSurfaceTemperaturesKelvin.size();
            bool anyMoltenPlanetaryCell = relief->planetaryCells->hasAuthoritativeMoltenSurface;
            if (!anyMoltenPlanetaryCell) {
                if (scanCache != nullptr && scanCache->valid &&
                    scanCache->sourceRunIdentity == relief->sourceRunIdentity &&
                    scanCache->sourceMatterRevision == relief->sourceMatterRevision &&
                    scanCache->cellCount == cellCount &&
                    scanCache->solidusTemperatureKelvin == solidusTemperatureKelvin) {
                    anyMoltenPlanetaryCell = scanCache->anyMoltenPlanetaryCell;
                } else {
                    anyMoltenPlanetaryCell = std::ranges::any_of(
                        relief->planetaryCells->cellSurfaceTemperaturesKelvin,
                        [solidusTemperatureKelvin](float cellTemperatureKelvin) noexcept {
                            return static_cast<double>(cellTemperatureKelvin) > solidusTemperatureKelvin;
                        });
                    if (scanCache != nullptr) {
                        *scanCache = CachedAmbientMoltenSkinScan{
                            .sourceRunIdentity = relief->sourceRunIdentity,
                            .sourceMatterRevision = relief->sourceMatterRevision,
                            .cellCount = cellCount,
                            .solidusTemperatureKelvin = solidusTemperatureKelvin,
                            .anyMoltenPlanetaryCell = anyMoltenPlanetaryCell,
                            .valid = true,
                        };
                    }
                }
            }
            if (!anyMoltenPlanetaryCell) {
                return uniforms;
            }
        }
        double meltGateStartKelvin = 0.0;
        double meltGateEndKelvin = 0.0;
        engine::surfaceExplorer::computeAmbientMoltenSkinGateKelvin(localFlow, meltGateStartKelvin, meltGateEndKelvin);
        const double referenceTemperatureKelvin =
            engine::surfaceExplorer::resolveAmbientMoltenSkinReferenceTemperatureKelvin(localFlow);
        uniforms.ambientMoltenSkinParameters = {
            static_cast<float>(referenceTemperatureKelvin),
            static_cast<float>(localFlow.ambientSkinTemperatureKelvin),
            static_cast<float>(meltGateStartKelvin),
            static_cast<float>(meltGateEndKelvin),
        };
    }
    return uniforms;
}

} // namespace derivean::render::world
