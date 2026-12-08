#include "world/service/WorldRenderer.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/constant/OrbitalGlobeGeometry.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "player/fn/ComputePlayerMapPose.hpp"
#include "world/type/WorldFragmentUniforms.hpp"
#include "globe/type/GlobeVertexUniforms.hpp"
#include "shadow/type/ShadowCascadeDrawPlan.hpp"
#include "lighting/type/WorldFrameLighting.hpp"
#include "world/type/WorldRenderView.hpp"
#include "surface/color/fn/BuildSurfaceGrainUniforms.hpp"
#include "surface/visibility/type/SurfaceVertexUniforms.hpp"
#include "surface/color/fn/ExtendLocalColorDepthRange.hpp"
#include "surface/visibility/constant/SurfaceQuadCapacity.hpp"
#include "globe/fn/DrawOrbitalPlayerMarker.hpp"
#include "sky/fn/BuildSkyDomeUniforms.hpp"
#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/common.hpp>

namespace derivean::render::world {

bool WorldRenderer::recordWorldColor(
    SDL_GPUCommandBuffer* commandBuffer,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const engine::world::SimulationWorldState& worldState,
    const SDL_GPUColorTargetInfo& colorTarget,
    SDL_GPUTexture* depthTargetTexture,
    SDL_GPUBuffer* materialTableBuffer,
    const WorldRenderView& view,
    const ShadowCascadeDrawPlan& shadowPlan,
    const WorldFrameLighting& lighting
) const {
    SDL_GPUDepthStencilTargetInfo depthTarget{};
    depthTarget.texture = depthTargetTexture;
    depthTarget.clear_depth = 0.0f; // Reversed-Z far plane
    depthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    depthTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, &depthTarget);
    if (renderPass == nullptr) {
        return false;
    }

    const float localDomainsMaxAltitudeMeters = static_cast<float>(engine::gpu::gpuSurfaceLocalDomainsMaxAltitudeMeters);
    const float spaceBlendT = std::clamp((view.cameraAltitudeMeters - localDomainsMaxAltitudeMeters) / 80000.0f, 0.0f, 1.0f);
    const float spaceBlendSmooth = spaceBlendT * spaceBlendT * (3.0f - 2.0f * spaceBlendT);
    const float atmosphericWeight = view.isOrbitalGlobe ? 0.0f : (1.0f - spaceBlendSmooth);
    // Use the observer's planet-relative zenith in both camera coordinate frames. This preserves
    // day/night adaptation across flight and orbit while giving every pixel the same exposure.
    const glm::vec3 observerPositionFromPlanetCenter = view.isOrbitalGlobe
        ? view.cameraPositionMeters
        : view.cameraPositionMeters + glm::vec3{0.0f, static_cast<float>(worldState.planetConfiguration.planetRadiusMeters), 0.0f};
    const float observerSunElevationSine = glm::dot(observerPositionFromPlanetCenter, view.shadingDirectionUnit) /
        std::max(glm::length(observerPositionFromPlanetCenter), 1.0e-6f);
    const bool usesCartographicLighting = view.isOrbitalGlobe &&
        (worldState.cameraState.orbitalFlatMapEnabled || worldState.cameraState.orbitalUnlitEnabled);
    constexpr float neutralCameraExposure = 0.94f;
    constexpr float nightCameraExposure = 1.48f;
    const float nightAdaptation = (lighting.solarIrradianceScale > 0.0 && !usesCartographicLighting)
        ? 1.0f - glm::smoothstep(-0.08f, 0.20f, observerSunElevationSine)
        : 0.0f;
    const float cameraExposure = std::lerp(neutralCameraExposure, nightCameraExposure, nightAdaptation);

    const bool shouldDrawSkyDome =
        (skyDomePipeline_ != nullptr) &&
        !(view.isOrbitalGlobe && worldState.cameraState.orbitalFlatMapEnabled);
    // Orbital surfaces and visible water undersides share the sky transport inputs.
    SkyDomeUniforms skyDomeUniforms{};
    if (shouldDrawSkyDome) {
        skyDomeUniforms = buildSkyDomeUniforms(
            worldState, view.viewProjectionMatrix, view.cameraPositionMeters, view.shadingDirectionUnit, cameraExposure, view.isOrbitalGlobe
        );
        skyDomeUniforms.skyAmbientIrradiance = glm::vec4{lighting.skyLight.skyAmbient, 0.0f};
        skyDomeUniforms.sunDirectIrradiance = glm::vec4{lighting.skyLight.sunDirect, 0.0f};
        skyDomeUniforms.submergedSunDirection = glm::vec4{lighting.skyLight.sunDirectionEnu, 0.0f};
    }
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &skyDomeUniforms, sizeof(skyDomeUniforms));

    WorldFragmentUniforms fragmentUniforms{};
    fragmentUniforms.viewFlags = glm::vec4{view.isOrbitalGlobe ? 1.0f : 0.0f, 0.0f, 0.0f, atmosphericWeight};
    fragmentUniforms.shadingDirection = glm::vec4{
        view.isOrbitalGlobe ? view.shadingDirectionUnit : lighting.skyLight.sunDirectionEnu,
        lighting.skyLight.sunElevationSine,
    };
    if (!view.isOrbitalGlobe) {
        fragmentUniforms.surfaceGrain = buildSurfaceGrainUniforms(view.surfaceFrame.residentGrainOriginEastMeters, view.surfaceFrame.residentGrainOriginNorthMeters);
    }
    fragmentUniforms.cameraPositionAndExposure = glm::vec4{view.surfaceFrame.residentSurfaceCameraPositionMeters, cameraExposure};
    fragmentUniforms.sunDirectRadiance = glm::vec4{lighting.skyLight.sunDirect, lighting.surfaceAtmosphericOpticalDepthScale};
    fragmentUniforms.skyAmbientRadiance = glm::vec4{lighting.skyLight.skyAmbient, 0.0f};
    fragmentUniforms.skySideRadiance = glm::vec4{lighting.skyLight.skySide, 0.0f};
    fragmentUniforms.skyAntiRadiance = glm::vec4{lighting.skyLight.skyAnti, 0.0f};
    fragmentUniforms.groundBounceRadiance = glm::vec4{lighting.skyLight.groundBounce, static_cast<float>(lighting.solarIrradianceScale)};
    const float markerDisplayScale = view.displayPixelScale > 0.0f ? view.displayPixelScale : 1.0f;
    fragmentUniforms.orbitalDisplayFlags = glm::vec4{
        worldState.cameraState.orbitalUnlitEnabled ? 1.0f : 0.0f, markerDisplayScale,
        engine::globe::orbitalGlobeRenderRadius, 0.0f,
    };
    engine::player::PlayerMapPose playerMapPose{};
    if (view.isOrbitalGlobe) {
        playerMapPose = engine::player::computePlayerMapPose(worldState);
        if (worldState.cameraState.orbitalFlatMapEnabled) {
            const auto& position = playerMapPose.positionDirection;
            const auto& heading = playerMapPose.headingDirection;
            const double cosineLatitude = std::hypot(position.coordinateX, position.coordinateZ);
            const bool atPole = cosineLatitude <= 1.0e-7;
            const double latitude = std::atan2(position.coordinateY, atPole ? 0.0 : cosineLatitude);
            if (atPole) {
                // At a pole the tangent heading selects the meridian along which the player will leave.
                fragmentUniforms.orbitalPlayerFlatPose = glm::vec4{
                    static_cast<float>(std::atan2(-heading.coordinateZ, heading.coordinateX)),
                    static_cast<float>(latitude), 0.0f, position.coordinateY > 0.0 ? -1.0f : 1.0f,
                };
            } else {
                const double longitude = std::atan2(-position.coordinateZ, position.coordinateX);
                const derivean::simulation::math::Vector3Double east{-std::sin(longitude), 0.0, -std::cos(longitude)};
                const auto north = derivean::simulation::math::computeCrossProduct(position, east);
                // Common cos(latitude) scale preserves the bearing as longitude stretches toward the pole.
                fragmentUniforms.orbitalPlayerFlatPose = glm::vec4{
                    static_cast<float>(longitude),
                    static_cast<float>(latitude),
                    static_cast<float>(derivean::simulation::math::computeDotProduct(heading, east)),
                    static_cast<float>(cosineLatitude * derivean::simulation::math::computeDotProduct(heading, north)),
                };
            }
        }
    }
    fragmentUniforms.orbitalFlatParams = glm::vec4{
        worldState.cameraState.orbitalFlatMapEnabled ? 1.0f : 0.0f,
        worldState.cameraState.orbitalFlatCenterLonRadians,
        worldState.cameraState.orbitalFlatCenterLatRadians,
        worldState.cameraState.orbitalFlatZoom,
    };
    fragmentUniforms.orbitalDiagnosticParameters = glm::vec4{
        view.isOrbitalGlobe
            ? static_cast<float>(static_cast<std::uint32_t>(worldState.cameraState.orbitalDiagnosticOverlayMode))
            : 0.0f,
        0.0f,
        0.0f,
        0.0f,
    };
    if (view.isOrbitalGlobe &&
        worldState.cameraState.orbitalDiagnosticOverlayMode == engine::camera::OrbitalDiagnosticOverlayMode::CrustAge) {
        constexpr double secondsPerJulianYear = 365.25 * 86400.0;
        const double ageScaleYears = std::max(
            1.0,
            std::max(worldState.elapsedSimulationSeconds, worldState.latestPlanetDiagnostics.maximumCrustAgeSeconds) /
                secondsPerJulianYear
        );
        fragmentUniforms.orbitalDiagnosticParameters.y = static_cast<float>(1.0 / std::log1p(ageScaleYears));
    }
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &fragmentUniforms, sizeof(fragmentUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &shadowPlan.fragmentUniforms, sizeof(shadowPlan.fragmentUniforms));

    std::array<SDL_GPUTextureSamplerBinding, kShadowCascadeCount> shadowSamplerBindings{};
    for (std::uint32_t c = 0U; c < kShadowCascadeCount; ++c) {
        shadowSamplerBindings[c] = SDL_GPUTextureSamplerBinding{shadowMapTextures_[c], shadowNearestClampSampler_};
    }
    SDL_BindGPUFragmentSamplers(renderPass, 0U, shadowSamplerBindings.data(), kShadowCascadeCount);

    if (materialTableBuffer != nullptr && cameraSubmergenceBuffer_ != nullptr) {
        SDL_GPUBuffer* fragmentStorageBuffers[2] = {materialTableBuffer, cameraSubmergenceBuffer_};
        SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, fragmentStorageBuffers, 2U);
    }

    const glm::vec4 orbitalGlobeParameters = glm::vec4{
        engine::globe::orbitalGlobeRenderRadius,
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
        kOrbitalGlobeRadialReliefScale,
        static_cast<float>(worldState.surfaceAnchor.hostingPlanetCellIndex),
    };
    bool drewOrbitalGlobe = false;
    if (view.isOrbitalGlobe) {
        drewOrbitalGlobe = recordOrbitalGlobe(
            commandBuffer, gpuSimulationEngine, worldState, renderPass, materialTableBuffer,
            view.viewProjectionMatrix, orbitalGlobeParameters
        );
    } else if (surfaceColumnsPipeline_ != nullptr) {
        if (view.drawLocalSurfaceDomains) {
            SDL_BindGPUGraphicsPipeline(renderPass, surfaceColumnsPipeline_);
            SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &visibleQuadsBuffer_, 1U);

            SurfaceVertexUniforms surfaceUniforms{};
            surfaceUniforms.viewProjectionMatrix = extendLocalColorDepthRange(view.surfaceFrame.residentSurfaceViewProjectionMatrix);
            surfaceUniforms.maximumQuadCapacity = kMaximumVisibleQuadCapacity;
            SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
            SDL_DrawGPUPrimitivesIndirect(renderPass, indirectDrawCommandBuffer_, 0U, 1U);
        }
        recordHorizonColor(
            commandBuffer, gpuSimulationEngine, worldState, renderPass, materialTableBuffer, view, fragmentUniforms
        );
    }

    // Draw full-screen Reversed-Z far-plane sky dome (z = 0.0, depth test >=, depth write off) strictly behind
    // uncovered sky pixels. Skip in 2:1 Flat Map mode to preserve a clean cartographic backdrop without 3D sun overlay.
    if (shouldDrawSkyDome) {
        SDL_BindGPUGraphicsPipeline(renderPass, skyDomePipeline_);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &skyDomeUniforms, sizeof(skyDomeUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &skyDomeUniforms, sizeof(skyDomeUniforms));
        SDL_DrawGPUPrimitives(renderPass, 3U, 1U, 0U, 0U);
    }

    SDL_EndGPURenderPass(renderPass);
    orbitalGlobeDepthRecorded_ = drewOrbitalGlobe && !worldState.cameraState.orbitalFlatMapEnabled;
    if (drewOrbitalGlobe) {
        drawOrbitalPlayerMarker(
            commandBuffer, orbitalPlayerMarkerPipeline_, colorTarget.texture, view.viewportSizePixels,
            worldState, gpuSimulationEngine, playerMapPose, view.viewProjectionMatrix, view.cameraPositionMeters, orbitalGlobeParameters,
            kOrbitalGlobeSubdivision, markerDisplayScale
        );
    }
    return true;
}

} // namespace derivean::render::world
