#include "thermal-globe/fn/DrawThermalGlobe.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "planet-temperature-map/schema/PlanetTemperatureMap.hpp"
#include "space-sky/fn/BuildPreviewSpaceSkyLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/schema/ThermalGlobeUniforms.hpp"

#include <glm/matrix.hpp>
#include <glm/geometric.hpp>
#include <cmath>
#include <numbers>

namespace derivean::render::world {

namespace {

[[nodiscard]] glm::vec4 projectSurfaceLocation(const engine::camera::CameraState& camera, glm::vec3 observer,
    const glm::mat4& viewProjection, glm::vec2 mapScale, float viewportAspectRatio,
    const std::optional<glm::dvec3>& direction) noexcept {
    if (!direction) return {};
    constexpr engine::camera::CameraState referenceCamera{};
    if (camera.orbitalFlatMapEnabled) {
        const auto referenceMapScale = engine::globe::computeOrbitalFlatMapScale(viewportAspectRatio, referenceCamera.orbitalFlatZoom);
        const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees({direction->x, direction->y, direction->z});
        constexpr double radiansPerDegree = std::numbers::pi / 180.0;
        const double longitude = std::remainder(geographic.longitudeDegrees * radiansPerDegree -
            camera.orbitalFlatCenterLonRadians, 2.0 * std::numbers::pi);
        const double latitude = geographic.latitudeDegrees * radiansPerDegree - camera.orbitalFlatCenterLatRadians;
        return {static_cast<float>(longitude / std::numbers::pi) * mapScale.x,
            static_cast<float>(latitude / (0.5 * std::numbers::pi)) * mapScale.y, 1.0f, mapScale.y / referenceMapScale.y};
    }
    constexpr float globeRadius = engine::globe::orbitalGlobeRenderRadius;
    const float surfaceDistance = camera.orbitalDistanceUnits - globeRadius;
    const auto normal = glm::vec3(*direction);
    if (surfaceDistance <= 0.0f || glm::dot(normal, observer) < globeRadius) return {};
    const auto clip = viewProjection * glm::vec4{normal * globeRadius, 1.0f};
    // At the center of the projection, linear magnification is inverse to distance from the surface.
    return {clip.x / clip.w, clip.y / clip.w, 1.0f, (referenceCamera.orbitalDistanceUnits - globeRadius) / surfaceDistance};
}

} // namespace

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
            .samplerCount = 2U,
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

bool drawThermalGlobe(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUTexture* colorTarget,
    SDL_GPUGraphicsPipeline* pipeline,
    const SpaceSkyTextures& skyTextures,
    const engine::camera::CameraState& camera,
    float viewportAspectRatio,
    float temperatureKelvin,
    float emissivity,
    std::optional<glm::dvec3> playerDirection, const PlanetTemperatureMap* regionalMap,
    bool showSurfaceTemperature, bool showRegionGrid
) {
    const auto projection = engine::camera::computeReversedZProjectionMatrix(
        camera.verticalFieldOfViewRadians, viewportAspectRatio, 0.08f, 100.0f
    );
    const auto mapScale = engine::globe::computeOrbitalFlatMapScale(viewportAspectRatio, camera.orbitalFlatZoom);
    static const SpaceSkyLayout spaceSky = buildPreviewSpaceSkyLayout();
    const auto viewProjection = projection * engine::camera::computeCameraViewMatrix(camera);
    const auto observer = engine::camera::computeActiveCameraPosition(camera);
    ThermalGlobeUniforms uniforms{
        .inverseViewProjection = glm::inverse(viewProjection),
        .cameraPositionAndRadius = {observer, engine::globe::orbitalGlobeRenderRadius},
        .temperatureEmissivityAndMapCenter = {
            temperatureKelvin, emissivity, camera.orbitalFlatCenterLonRadians, camera.orbitalFlatCenterLatRadians,
        },
        .mapScaleAndVisibility = {mapScale.x, mapScale.y, camera.orbitalFlatMapEnabled ? 1.0f : 0.0f, camera.orbitalUnlitEnabled ? 1.0f : 0.0f},
        .spaceSky = spaceSky,
        .surfaceLocationArrow = projectSurfaceLocation(camera, observer, viewProjection, mapScale, viewportAspectRatio, playerDirection),
        .regionalMapOptions = {}, .regionalDirections = {}, .regionalColors = {}, .regionalNeighborGroups = {},
    };
    if (regionalMap != nullptr) {
        uniforms.regionalMapOptions = {1.0f, showSurfaceTemperature ? 1.0f : 0.0f, showRegionGrid ? 1.0f : 0.0f, 0.0f};
        uniforms.regionalDirections = regionalMap->directions;
        uniforms.regionalColors = showSurfaceTemperature ? regionalMap->temperatureColors : regionalMap->emissionColors;
        if (showRegionGrid) uniforms.regionalNeighborGroups = regionalMap->neighborGroups;
    }
    SDL_GPUColorTargetInfo target{};
    target.texture = colorTarget;
    target.clear_color = {0.015f, 0.014f, 0.022f, 1.0f};
    target.load_op = SDL_GPU_LOADOP_CLEAR;
    target.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = SDL_BeginGPURenderPass(commandBuffer, &target, 1U, nullptr);
    if (pass == nullptr) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    skyTextures.bind(pass);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
    SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(pass);
    return true;
}

} // namespace derivean::render::world
