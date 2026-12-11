#include "thermal-globe/fn/DrawThermalGlobe.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe-axis/fn/ProjectGlobeAxis.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-location-marker/fn/ProjectFlatSurfaceMarker.hpp"
#include "thermal-globe/schema/ThermalGlobeUniforms.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <cmath>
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
            .storageBufferCount = 5U,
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
                      float viewportAspectRatio, float temperatureKelvin, float emissivity,
                      const SpaceSkyLayout& spaceSky, std::optional<SurfaceLocationMarker> playerMarker,
                      const PlanetSurfaceMap* regionalMap, engine::camera::OrbitalDiagnosticOverlayMode mapMode,
                      bool showRegionGrid, bool showVectorOverlay, bool showEdgeOverlay) {
    if (!storageBuffers.prepareForMap(commandBuffer, regionalMap, mapMode, showVectorOverlay, showEdgeOverlay)) {
        return false;
    }

    const auto projection =
        engine::camera::computeReversedZProjectionMatrix(camera.verticalFieldOfViewRadians, viewportAspectRatio,
                                                         engine::globe::orbitalGlobeNearPlaneDistanceUnits, 100.0f);
    const auto mapScale = engine::globe::computeOrbitalFlatMapScale(viewportAspectRatio, camera.orbitalFlatZoom);
    const auto viewProjection = projection * engine::camera::computeCameraViewMatrix(camera);
    const auto observer = engine::camera::computeActiveCameraPosition(camera);
    constexpr float globeRadius = engine::globe::orbitalGlobeRenderRadius;
    constexpr float metersPerOrbitalUnit =
        static_cast<float>(::derivean::simulation::secularThermal::planetReferenceRadiusMeters / globeRadius);
    ThermalGlobeUniforms uniforms{
        .inverseViewProjection = glm::inverse(viewProjection),
        .cameraPositionAndRadius = {observer, globeRadius},
        .temperatureEmissivityAndMapCenter =
            {
                temperatureKelvin,
                emissivity,
                camera.orbitalFlatCenterLongitudeRadians,
                camera.orbitalFlatCenterLatitudeRadians,
            },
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
        .regionalGridCountsAndFlags = {0U, 0U, 0U, 0U},
        .rootHierarchyNodeIndices = {},
    };
    if (playerMarker) {
        if (camera.orbitalFlatMapEnabled) {
            uniforms.flatMarkerLocationAndHeading = projectFlatSurfaceMarker(camera, mapScale, *playerMarker);
        } else {
            const auto normal = glm::vec3(playerMarker->surfaceDirection);
            const auto clip = viewProjection * glm::vec4{normal * globeRadius, 1.0f};
            uniforms.globeMarkerNormalAndDepth = {normal, clip.w / globeRadius};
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
        const bool vectorsAvailable =
            showVectorOverlay && regionalMap->tangentVectorsAndStrengths.size() == grid.totalCellCount;
        const bool edgeOverlaysAvailable = showEdgeOverlay && !grid.edges.empty() &&
                                           regionalMap->edgeOverlayColorsAndWeights.size() == grid.edges.size();
        uniforms.regionalMapOptionsAndMetersPerOrbitalUnit = {
            1.0f,
            layer != nullptr ? 1.0f : 0.0f,
            showRegionGrid ? 1.0f : 0.0f,
            metersPerOrbitalUnit,
        };
        uniforms.regionalGridCountsAndFlags = {
            grid.totalCellCount,
            static_cast<std::uint32_t>(grid.edges.size()),
            vectorsAvailable ? 1U : 0U,
            edgeOverlaysAvailable ? 1U : 0U,
        };
        uniforms.rootHierarchyNodeIndices = storageBuffers.rootHierarchyNodeIndices();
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
