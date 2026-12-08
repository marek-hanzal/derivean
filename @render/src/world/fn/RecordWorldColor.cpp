#include "world/service/WorldRenderer.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/constant/OrbitalGlobeGeometry.hpp"
#include "world/type/WorldFragmentUniforms.hpp"
#include "lighting/type/WorldFrameLighting.hpp"
#include "world/type/WorldRenderView.hpp"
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
    const WorldRenderView& view,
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

    const float observerSunElevationSine = glm::dot(view.cameraPositionMeters, view.shadingDirectionUnit) /
        std::max(glm::length(view.cameraPositionMeters), 1.0e-6f);
    const bool usesCartographicLighting = worldState.cameraState.orbitalFlatMapEnabled || worldState.cameraState.orbitalUnlitEnabled;
    constexpr float neutralCameraExposure = 0.94f;
    constexpr float nightCameraExposure = 1.48f;
    const float nightAdaptation = (lighting.solarIrradianceScale > 0.0 && !usesCartographicLighting)
        ? 1.0f - glm::smoothstep(-0.08f, 0.20f, observerSunElevationSine)
        : 0.0f;
    const float cameraExposure = std::lerp(neutralCameraExposure, nightCameraExposure, nightAdaptation);

    const bool shouldDrawSkyDome = !worldState.cameraState.orbitalFlatMapEnabled;
    const auto skyDomeUniforms = buildSkyDomeUniforms(
        worldState, view.viewProjectionMatrix, view.cameraPositionMeters, view.shadingDirectionUnit, cameraExposure
    );
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &skyDomeUniforms, sizeof(skyDomeUniforms));

    WorldFragmentUniforms fragmentUniforms{};
    fragmentUniforms.shadingDirection = glm::vec4{view.shadingDirectionUnit, 0.0f};
    fragmentUniforms.cameraExposureAndLightingScale = glm::vec4{
        cameraExposure, lighting.surfaceAtmosphericOpticalDepthScale,
        static_cast<float>(lighting.solarIrradianceScale), 0.0f,
    };
    fragmentUniforms.orbitalDisplayFlags = glm::vec4{
        worldState.cameraState.orbitalUnlitEnabled ? 1.0f : 0.0f, engine::globe::orbitalGlobeRenderRadius, 0.0f, 0.0f,
    };
    fragmentUniforms.orbitalFlatParams = glm::vec4{
        worldState.cameraState.orbitalFlatMapEnabled ? 1.0f : 0.0f,
        worldState.cameraState.orbitalFlatCenterLonRadians,
        worldState.cameraState.orbitalFlatCenterLatRadians,
        worldState.cameraState.orbitalFlatZoom,
    };
    fragmentUniforms.orbitalDiagnosticParameters = glm::vec4{
        static_cast<float>(static_cast<std::uint32_t>(worldState.cameraState.orbitalDiagnosticOverlayMode)),
        0.0f,
        0.0f,
        0.0f,
    };
    if (worldState.cameraState.orbitalDiagnosticOverlayMode == engine::camera::OrbitalDiagnosticOverlayMode::CrustAge) {
        constexpr double secondsPerJulianYear = 365.25 * 86400.0;
        const double ageScaleYears = std::max(
            1.0,
            std::max(worldState.elapsedSimulationSeconds, worldState.latestPlanetDiagnostics.maximumCrustAgeSeconds) /
                secondsPerJulianYear
        );
        fragmentUniforms.orbitalDiagnosticParameters.y = static_cast<float>(1.0 / std::log1p(ageScaleYears));
    }
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &fragmentUniforms, sizeof(fragmentUniforms));
    const glm::vec4 orbitalGlobeParameters{
        engine::globe::orbitalGlobeRenderRadius,
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
        kOrbitalGlobeRadialReliefScale,
        0.0f,
    };
    orbitalGlobeDepthRecorded_ = recordOrbitalGlobe(
        commandBuffer, gpuSimulationEngine, worldState, renderPass, view.viewProjectionMatrix, orbitalGlobeParameters
    );

    // Draw full-screen Reversed-Z far-plane sky dome (z = 0.0, depth test >=, depth write off) strictly behind
    // uncovered sky pixels. Skip in 2:1 Flat Map mode to preserve a clean cartographic backdrop without 3D sun overlay.
    if (shouldDrawSkyDome) {
        SDL_BindGPUGraphicsPipeline(renderPass, skyDomePipeline_);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &skyDomeUniforms, sizeof(skyDomeUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &skyDomeUniforms, sizeof(skyDomeUniforms));
        SDL_DrawGPUPrimitives(renderPass, 3U, 1U, 0U, 0U);
    }

    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace derivean::render::world
