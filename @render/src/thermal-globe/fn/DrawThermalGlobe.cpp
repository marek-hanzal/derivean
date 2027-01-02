// Cohesive ThermalGlobe pipeline acquisition and orbital/flat-map draw encoder (286 lines): builds cached fullscreen
// PSOs, packs uniforms with active SDR/EDR/HDR10 display output metadata, and records the fullscreen render pass.
#include "thermal-globe/fn/DrawThermalGlobe.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "device/fn/ConvertHighDynamicRangeReadback.hpp"
#include "device/fn/GpuCommandCounters.hpp"
#include "device/fn/SwapchainColorSpaceNegotiation.hpp"
#include "eclipse-light/fn/ComputePlanetaryUmbralRefraction.hpp"
#include "globe-axis/fn/ProjectGlobeAxis.hpp"
#include "globe-tiles/fn/BuildGlobeTileSelectionRequest.hpp"
#include "surface-location-marker/fn/ProjectFlatSurfaceMarker.hpp"
#include "thermal-globe/fn/EvaluateOrbitalGlobeExposure.hpp"
#include "thermal-globe/schema/ThermalGlobeUniforms.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <glm/gtc/matrix_inverse.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {
namespace {

[[nodiscard]] SDL_FColor resolveThermalGlobeClearColor(bool outputLinearHdr,
                                                       device::DisplayOutputMode displayOutputMode,
                                                       float paperWhiteLuminanceNits) noexcept {
    if (outputLinearHdr) {
        return {0.0f, 0.0f, 0.0f, 1.0f};
    }
    constexpr double backdropSrgbRed = 0.010;
    constexpr double backdropSrgbGreen = 0.012;
    constexpr double backdropSrgbBlue = 0.018;
    if (displayOutputMode == device::DisplayOutputMode::StandardDynamicRange) {
        return {static_cast<float>(backdropSrgbRed), static_cast<float>(backdropSrgbGreen),
                static_cast<float>(backdropSrgbBlue), 1.0f};
    }
    // All three backdrop components lie strictly inside the linear sRGB toe (<= 0.04045).
    const double linearRed = backdropSrgbRed / 12.92;
    const double linearGreen = backdropSrgbGreen / 12.92;
    const double linearBlue = backdropSrgbBlue / 12.92;
    if (displayOutputMode == device::DisplayOutputMode::AppleExtendedDynamicRange) {
        return {static_cast<float>(linearRed), static_cast<float>(linearGreen), static_cast<float>(linearBlue), 1.0f};
    }
    const double paperWhiteNits = static_cast<double>(paperWhiteLuminanceNits);
    const double rec2020RedNits =
        (0.627404 * linearRed + 0.329282 * linearGreen + 0.043313 * linearBlue) * paperWhiteNits;
    const double rec2020GreenNits =
        (0.069097 * linearRed + 0.919540 * linearGreen + 0.011361 * linearBlue) * paperWhiteNits;
    const double rec2020BlueNits =
        (0.016391 * linearRed + 0.088013 * linearGreen + 0.895596 * linearBlue) * paperWhiteNits;
    return {static_cast<float>(device::encodeNitsToPqSt2084Reference(rec2020RedNits)),
            static_cast<float>(device::encodeNitsToPqSt2084Reference(rec2020GreenNits)),
            static_cast<float>(device::encodeNitsToPqSt2084Reference(rec2020BlueNits)), 1.0f};
}

} // namespace

SDL_GPUGraphicsPipeline* acquireThermalGlobePipeline(const device::GraphicsDevice& graphicsDevice,
                                                     SDL_GPUTextureFormat targetFormat) {
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "ThermalGlobePipeline", targetFormat, [&](SDL_GPUDevice* gpuDevice) -> SDL_GPUGraphicsPipeline* {
            SDL_GPUShader* vertexShader = graphicsDevice.createEmbeddedShader({
                .resourcePath = "shader/thermal-globe/ThermalGlobe.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .uniformBufferCount = 1U,
            });
            if (vertexShader == nullptr) {
                return nullptr;
            }
            SDL_GPUShader* fragmentShader = graphicsDevice.createEmbeddedShader({
                .resourcePath = "shader/thermal-globe/ThermalGlobe.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 4U,
                .storageBufferCount = 6U,
                .uniformBufferCount = 1U,
            });
            if (fragmentShader == nullptr) {
                SDL_ReleaseGPUShader(gpuDevice, vertexShader);
                return nullptr;
            }

            SDL_GPUColorTargetDescription colorTargetDescription{};
            colorTargetDescription.format = targetFormat;
            colorTargetDescription.blend_state.enable_blend = false;

            SDL_GPUGraphicsPipelineCreateInfo pipelineCreateDescription{};
            pipelineCreateDescription.vertex_shader = vertexShader;
            pipelineCreateDescription.fragment_shader = fragmentShader;
            pipelineCreateDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineCreateDescription.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            pipelineCreateDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
            pipelineCreateDescription.target_info.num_color_targets = 1U;
            pipelineCreateDescription.target_info.color_target_descriptions = &colorTargetDescription;
            pipelineCreateDescription.target_info.has_depth_stencil_target = false;

            SDL_GPUGraphicsPipeline* pipeline = SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineCreateDescription);
            SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
            SDL_ReleaseGPUShader(gpuDevice, vertexShader);
            return pipeline;
        });
}

bool drawThermalGlobe(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                      SDL_GPUGraphicsPipeline* pipeline, const SpaceSkyTextures& skyTextures,
                      ThermalGlobeStorageBuffers& storageBuffers, const engine::camera::CameraState& camera,
                      float viewportAspectRatio, float temperatureKelvin, float emissivity,
                      const SpaceSkyLayout& spaceSky, const std::optional<SurfaceLocationMarker>& marker,
                      const PlanetSurfaceMap* regionalMap, engine::camera::OrbitalDiagnosticOverlayMode mapMode,
                      bool showRegionGrid, engine::camera::VectorOverlayMode vectorOverlayMode, bool showEdgeOverlay,
                      std::optional<SDL_Rect> viewport, bool outputLinearHdr, bool showContours,
                      const device::SwapchainColorSpaceConfiguration& displayOutputConfiguration) {
    if (pipeline == nullptr || colorTarget == nullptr) {
        return false;
    }

    const auto mapScale = engine::camera::computeOrbitalFlatMapScale(viewportAspectRatio, camera.orbitalFlatZoom);
    auto clampedCamera = camera;
    clampedCamera.orbitalFlatCenterLatitudeRadians =
        engine::camera::clampOrbitalFlatMapCenterLatitude(camera.orbitalFlatCenterLatitudeRadians, mapScale.y);
    const auto orbitalBasis = engine::camera::computeOrbitalBasis(clampedCamera.orbitalOrientation);
    const double tangentHalfFieldOfView = std::tan(0.5 * static_cast<double>(camera.verticalFieldOfViewRadians));
    const bool hasPlanet =
        regionalMap != nullptr && regionalMap->grid != nullptr && regionalMap->grid->totalCellCount > 0U;
    const float globeRadius = hasPlanet ? engine::camera::orbitalGlobeRenderRadius : 0.0f;

    const GlobeTileSelectionRequest tileSelectionRequest = buildGlobeTileSelectionRequest(
        clampedCamera, orbitalBasis, viewportAspectRatio, tangentHalfFieldOfView, globeRadius, mapScale, viewport);
    if (!storageBuffers.prepareForMap(commandBuffer, regionalMap, mapMode, vectorOverlayMode, showEdgeOverlay,
                                      &tileSelectionRequest)) {
        return false;
    }

    const double altitudeUnits =
        hasPlanet
            ? std::max(0.0, static_cast<double>(clampedCamera.orbitalDistanceUnits) - static_cast<double>(globeRadius))
            : static_cast<double>(clampedCamera.orbitalDistanceUnits);
    const float dynamicNearPlaneUnits =
        engine::camera::computeOrbitalNearPlaneDistanceUnits(clampedCamera.orbitalDistanceUnits, globeRadius);
    const auto projection = engine::camera::computeReversedZProjectionMatrix(
        camera.verticalFieldOfViewRadians, viewportAspectRatio, dynamicNearPlaneUnits,
        engine::camera::orbitalGlobeFarPlaneDistanceUnits);
    const auto viewProjection = projection * engine::camera::computeCameraViewMatrix(clampedCamera);
    const auto observer = engine::camera::computeActiveCameraPosition(clampedCamera);
    const double planetRadiusMeters = hasPlanet ? regionalMap->meanSurfaceRadiusMeters : 6.371e6;
    const float metersPerOrbitalUnit =
        static_cast<float>(planetRadiusMeters / static_cast<double>(engine::camera::orbitalGlobeRenderRadius));
    const auto inverseViewProjection = glm::inverse(viewProjection);
    const bool diagnosticOverlayActive = hasPlanet && selectPlanetSurfaceMapLayer(*regionalMap, mapMode) != nullptr;
    const bool isElevationLayer =
        diagnosticOverlayActive && mapMode == engine::camera::OrbitalDiagnosticOverlayMode::Elevation;
    const float targetExposureScale = evaluateOrbitalGlobeCameraExposure(
        hasPlanet ? regionalMap : nullptr, clampedCamera, inverseViewProjection, observer, globeRadius, mapScale,
        emissivity, spaceSky, diagnosticOverlayActive);
    const std::uint64_t mapIdentity = hasPlanet ? reinterpret_cast<std::uintptr_t>(regionalMap->grid.get()) : 0U;
    const std::uint64_t visualRevision = hasPlanet ? regionalMap->visualRevision : 0U;
    const float cameraExposureScale = storageBuffers.resolveAdaptedOrbitalExposure(
        targetExposureScale, mapIdentity, visualRevision, clampedCamera.orbitalFlatMapEnabled,
        clampedCamera.orbitalDaylightEnabled, diagnosticOverlayActive);
    const bool tileAtlasReady = hasPlanet && storageBuffers.isTileAtlasReady();

    const AtmosphericOpticalUniforms resolvedOrbitalOptics =
        hasPlanet ? resolveAtmosphericOpticalUniforms(static_cast<float>(regionalMap->surfaceAtmosphericPressureScale),
                                                      regionalMap->atmosphericOptics)
                  : AtmosphericOpticalUniforms{};
    SpaceSkyLayout resolvedSpaceSky = spaceSky;
    if (hasPlanet) {
        resolvedSpaceSky.planetaryUmbralRefraction = computePlanetaryUmbralRefraction(
            regionalMap->surfaceAtmosphericPressureScale, regionalMap->atmosphericScaleHeightMeters, planetRadiusMeters,
            resolvedOrbitalOptics);
    }

    const float clampedPaperWhiteLuminanceNits =
        std::isfinite(displayOutputConfiguration.sdrPaperWhiteNits)
            ? std::clamp(displayOutputConfiguration.sdrPaperWhiteNits, device::minimumSdrPaperWhiteNits,
                         device::maximumSdrPaperWhiteNits)
            : device::defaultReferenceSdrPaperWhiteNits;
    const device::DisplayOutputMode activeDisplayOutputMode =
        outputLinearHdr ? device::DisplayOutputMode::StandardDynamicRange : displayOutputConfiguration.activeOutputMode;

    ThermalGlobeUniforms uniforms{
        .inverseViewProjection = inverseViewProjection,
        .cameraPositionAndRadius = {observer, globeRadius},
        .temperatureEmissivityAndMapCenter = {temperatureKelvin, emissivity,
                                              clampedCamera.orbitalFlatCenterLongitudeRadians,
                                              clampedCamera.orbitalFlatCenterLatitudeRadians},
        .mapScaleAndVisibility = {mapScale.x, mapScale.y,
                                  (hasPlanet && clampedCamera.orbitalFlatMapEnabled) ? 1.0f : 0.0f,
                                  clampedCamera.orbitalDaylightEnabled ? 1.0f : 0.0f},
        .spaceSky = resolvedSpaceSky,
        .regionalMapOptionsAndMetersPerOrbitalUnit = {0.0f, 0.0f, 0.0f, metersPerOrbitalUnit},
        .atmosphericShellParameters = {hasPlanet ? static_cast<float>(regionalMap->surfaceAtmosphericPressureScale)
                                                 : 0.0f,
                                       hasPlanet ? static_cast<float>(regionalMap->atmosphericScaleHeightMeters)
                                                 : 8400.0f,
                                       static_cast<float>(planetRadiusMeters), cameraExposureScale},
        .outputModeAndPadding = {outputLinearHdr ? 1U : 0U, isElevationLayer ? 1U : 0U, tileAtlasReady ? 1U : 0U,
                                 showContours ? 1U : 0U},
        .atmosphericOptics = resolvedOrbitalOptics,
        .cameraRightAndAspect = {glm::vec3(orbitalBasis.rightDirection), viewportAspectRatio},
        .cameraUpAndTangentHalfFieldOfView = {glm::vec3(orbitalBasis.upDirection),
                                              static_cast<float>(tangentHalfFieldOfView)},
        .cameraForwardAndAltitudeUnits = {glm::vec3(-orbitalBasis.backDirection), static_cast<float>(altitudeUnits)},
        .tileAtlasDatumAndElevationBounds =
            {
                hasPlanet ? static_cast<float>(regionalMap->seaLevelReferenceMeters) : 0.0f,
                hasPlanet ? static_cast<float>(regionalMap->elevationNegativeBoundMeters) : -10000.0f,
                hasPlanet ? static_cast<float>(regionalMap->elevationPositiveBoundMeters) : 10000.0f,
                0.0f,
            },
        .displayOutputModeAndPaperWhiteNits =
            {
                static_cast<float>(activeDisplayOutputMode),
                clampedPaperWhiteLuminanceNits,
                0.0f,
                0.0f,
            },
    };

    if (hasPlanet && marker) {
        if (clampedCamera.orbitalFlatMapEnabled) {
            uniforms.flatMarkerLocationAndHeading = projectFlatSurfaceMarker(clampedCamera, mapScale, *marker);
        } else {
            const auto normal = glm::vec3(marker->surfaceDirection);
            const auto clip = viewProjection * glm::vec4{normal * globeRadius, 1.0f};
            uniforms.globeMarkerNormalAndDepth = {normal, clip.w / globeRadius};
            uniforms.globeMarkerHeadingAndProjectionScale = {glm::vec3(marker->tangentHeading),
                                                             static_cast<float>(tangentHalfFieldOfView)};
        }
    }

    if (hasPlanet) {
        const auto& grid = *regionalMap->grid;
        if (!camera.orbitalFlatMapEnabled) {
            const ProjectedGlobeAxis axis = projectGlobeAxis(viewProjection, globeRadius);
            uniforms.projectedNorthAxis = axis.northPoleAndGuide;
            uniforms.projectedSouthAxis = axis.southPoleAndGuide;
        }
        const auto* layer = selectPlanetSurfaceMapLayer(*regionalMap, mapMode);
        const auto activeVectors = selectPlanetSurfaceMapVectorOverlay(*regionalMap, vectorOverlayMode);
        const bool vectorsAvailable =
            vectorOverlayMode != engine::camera::VectorOverlayMode::None && activeVectors.size() == grid.totalCellCount;
        const bool edgeOverlaysAvailable = showEdgeOverlay && !grid.edges.empty() &&
                                           regionalMap->edgeOverlayColorsAndWeights.size() == grid.edges.size();
        uniforms.regionalMapOptionsAndMetersPerOrbitalUnit = {1.0f, layer != nullptr ? 1.0f : 0.0f,
                                                              showRegionGrid ? 1.0f : 0.0f, metersPerOrbitalUnit};
        uniforms.regionalGridCountsAndFlags = {grid.totalCellCount, static_cast<std::uint32_t>(grid.edges.size()),
                                               vectorsAvailable ? 1U : 0U, edgeOverlaysAvailable ? 1U : 0U};
        uniforms.rootHierarchyNodeIndices = storageBuffers.rootHierarchyNodeIndices();
    }

    SDL_GPUColorTargetInfo target{};
    target.texture = colorTarget;
    target.clear_color =
        resolveThermalGlobeClearColor(outputLinearHdr, activeDisplayOutputMode, clampedPaperWhiteLuminanceNits);
    target.load_op = SDL_GPU_LOADOP_CLEAR;
    target.store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(commandBuffer, &target, 1U, nullptr);
    if (pass == nullptr) {
        storageBuffers.finishSubmission(false);
        return false;
    }
    if (viewport && viewport->w > 0 && viewport->h > 0) {
        const SDL_GPUViewport gpuViewport{static_cast<float>(viewport->x),
                                          static_cast<float>(viewport->y),
                                          static_cast<float>(viewport->w),
                                          static_cast<float>(viewport->h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(pass, &gpuViewport);
        SDL_SetGPUScissor(pass, &*viewport);
    }
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    skyTextures.bind(pass);
    storageBuffers.bindTileAtlasSamplers(pass);
    storageBuffers.bind(pass);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    device::drawGpuPrimitives(pass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(pass);
    return true;
}

} // namespace derivean::render::world
