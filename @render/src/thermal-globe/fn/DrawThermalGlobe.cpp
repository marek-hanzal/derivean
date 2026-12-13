#include "thermal-globe/fn/DrawThermalGlobe.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe-axis/fn/ProjectGlobeAxis.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-location-marker/fn/ProjectFlatSurfaceMarker.hpp"
#include "thermal-globe/schema/ThermalGlobeUniforms.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <cmath>
#include <glm/mat3x3.hpp>
#include <glm/matrix.hpp>

namespace derivean::render::world {

SDL_GPUGraphicsPipeline* acquireThermalGlobePipeline(const device::GraphicsDevice& graphicsDevice) {
    const auto colorFormat = graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline("thermal-globe", colorFormat, [&](SDL_GPUDevice* gpuDevice) {
        auto* vertexShader = graphicsDevice.createEmbeddedShader({
            .resourcePath = "shader/thermal-globe/ThermalGlobe.vert",
            .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
            .uniformBufferCount = 1U,
        });
        auto* fragmentShader = graphicsDevice.createEmbeddedShader({
            .resourcePath = "shader/thermal-globe/ThermalGlobe.frag",
            .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
            .samplerCount = 3U,
            .storageBufferCount = 1U,
            .uniformBufferCount = 1U,
        });
        SDL_GPUGraphicsPipeline* pipeline = nullptr;
        if (vertexShader != nullptr && fragmentShader != nullptr) {
            SDL_GPUColorTargetDescription colorTargetDescription{};
            colorTargetDescription.format = colorFormat;
            SDL_GPUGraphicsPipelineCreateInfo pipelineInfo{};
            pipelineInfo.vertex_shader = vertexShader;
            pipelineInfo.fragment_shader = fragmentShader;
            pipelineInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineInfo.target_info.color_target_descriptions = &colorTargetDescription;
            pipelineInfo.target_info.num_color_targets = 1U;
            pipeline = SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineInfo);
        }
        if (vertexShader != nullptr) {
            SDL_ReleaseGPUShader(gpuDevice, vertexShader);
        }
        if (fragmentShader != nullptr) {
            SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
        }
        return pipeline;
    });
}

bool drawThermalGlobe(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                      SDL_GPUGraphicsPipeline* pipeline, const SpaceSkyTextures& skyTextures,
                      ThermalGlobeStorageBuffers& storageBuffers, const engine::camera::CameraState& camera,
                      float viewportAspectRatio, double planetRadiusMeters, const SpaceSkyLayout& spaceSky,
                      std::optional<SurfaceLocationMarker> playerMarker, const PlanetSurfaceMap* regionalMap,
                      engine::camera::OrbitalDiagnosticOverlayMode mapMode, bool showRegionGrid) {
    // Keep an unavailable interval distinct from a measured zero. The inspector
    // explains the natural surface fallback. Malformed partial layers still fail upload.
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    if (regionalMap && mapMode == Mode::SolarEnergy && isEmptyPlanetSurfaceMapLayer(regionalMap->solarEnergy)) {
        mapMode = Mode::NaturalSurface;
    }
    if (!storageBuffers.prepareForMap(commandBuffer, regionalMap, mapMode)) {
        return false;
    }

    const auto projection =
        engine::camera::computeReversedZProjectionMatrix(camera.verticalFieldOfViewRadians, viewportAspectRatio,
                                                         engine::globe::orbitalGlobeNearPlaneDistanceUnits, 100.0f);
    const auto mapScale = engine::globe::computeOrbitalFlatMapScale(viewportAspectRatio, camera.orbitalFlatZoom);
    const auto view = engine::camera::computeCameraViewMatrix(camera);
    const auto viewProjection = projection * view;
    // Rotate directions directly. Subtracting the eye from a world-space near-plane
    // point loses enough precision to change the clicked owner at a column edge.
    auto clipToRay = glm::mat4(glm::transpose(glm::mat3(view)));
    clipToRay[0] /= projection[0][0];
    clipToRay[1] /= projection[1][1];
    clipToRay[2] *= -1.f;
    const auto observer = engine::camera::computeActiveCameraPosition(camera);
    constexpr float globeRadius = engine::globe::orbitalGlobeRenderRadius;
    const float metersPerOrbitalUnit = static_cast<float>(planetRadiusMeters / globeRadius);
    ThermalGlobeUniforms uniforms{
        .clipToRay = clipToRay,
        .cameraPositionAndRadius = {observer, globeRadius},
        .mapCenterRadiansAndHeightBoundsMeters = {camera.orbitalFlatCenterLongitudeRadians,
                                                  camera.orbitalFlatCenterLatitudeRadians, 0.0f, 0.0f},
        .mapScaleAndVisibility =
            {
                mapScale.x,
                mapScale.y,
                camera.orbitalFlatMapEnabled ? 1.0f : 0.0f,
                camera.orbitalUnlitEnabled ? 1.0f : 0.0f,
            },
        .spaceSky = spaceSky,
        .flatMarkerLocationAndHeading = {},
        .globeMarkerNormalAndDepth = {},
        .globeMarkerHeadingAndProjectionScale = {},
        .projectedGlobeAxis = {},
        .regionalMapOptionsAndMetersPerOrbitalUnit = {0.0f, 0.0f, 0.0f, metersPerOrbitalUnit},
        .regionalGridCounts = {0U, 0U, 0U, 0U},
    };
    if (playerMarker) {
        if (camera.orbitalFlatMapEnabled) {
            uniforms.flatMarkerLocationAndHeading = projectFlatSurfaceMarker(camera, mapScale, *playerMarker);
        } else {
            const auto normal = glm::vec3(playerMarker->surfaceDirection);
            float markerRadius = globeRadius;
            if (regionalMap && regionalMap->grid && regionalMap->inventory) {
                const auto& direction = playerMarker->surfaceDirection;
                const auto cell =
                    ::derivean::world::locateSurfaceCell(*regionalMap->grid, {direction.x, direction.y, direction.z});
                if (cell < regionalMap->surfaceHeight.values.size()) {
                    markerRadius += static_cast<float>(regionalMap->surfaceHeight.values[cell]) / metersPerOrbitalUnit;
                }
            }
            const auto clip = viewProjection * glm::vec4{normal * markerRadius, 1.0f};
            uniforms.globeMarkerNormalAndDepth = {normal, clip.w / markerRadius};
            uniforms.globeMarkerHeadingAndProjectionScale = {
                glm::vec3(playerMarker->tangentHeading),
                std::tan(0.5f * camera.verticalFieldOfViewRadians),
            };
        }
    }
    if (regionalMap != nullptr && regionalMap->grid != nullptr && regionalMap->grid->totalCellCount > 0U) {
        const auto& grid = *regionalMap->grid;
        if (!camera.orbitalFlatMapEnabled) {
            uniforms.projectedGlobeAxis = projectGlobeAxis(viewProjection, globeRadius);
        }
        const auto* layer = selectPlanetSurfaceMapLayer(*regionalMap, mapMode);
        const auto survey = (mapMode == Mode::Magma || mapMode == Mode::Lava) ? 4U
                            : mapMode == Mode::Relief                         ? 3U
                            : mapMode == Mode::Plates                         ? 2U
                            : mapMode == Mode::Faults                         ? 1U
                                                                              : 0U;
        uniforms.regionalMapOptionsAndMetersPerOrbitalUnit = {
            1.0f,
            layer != nullptr || survey != 0U ? 1.0f : 0.0f,
            showRegionGrid ? 1.0f : 0.0f,
            metersPerOrbitalUnit,
        };
        uniforms.mapCenterRadiansAndHeightBoundsMeters.z = static_cast<float>(regionalMap->surfaceHeight.minimum);
        uniforms.mapCenterRadiansAndHeightBoundsMeters.w = static_cast<float>(regionalMap->surfaceHeight.maximum);
        const auto colorCount = survey >= 2U ? grid.totalCellCount
                                : layer      ? static_cast<std::uint32_t>(layer->colors.size())
                                             : 0U;
        uniforms.regionalGridCounts = {grid.totalCellCount, grid.panelWidth, colorCount, survey};
    }

    SDL_GPUColorTargetInfo target{};
    target.texture = colorTarget;
    target.clear_color = {0.015f, 0.014f, 0.022f, 1.0f};
    target.load_op = SDL_GPU_LOADOP_CLEAR;
    target.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = SDL_BeginGPURenderPass(commandBuffer, &target, 1U, nullptr);
    if (pass == nullptr) {
        storageBuffers.finishSubmission(false);
        return false;
    }
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    skyTextures.bind(pass);
    storageBuffers.bind(pass);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(pass);
    return true;
}

} // namespace derivean::render::world
