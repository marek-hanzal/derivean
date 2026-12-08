#include "world/service/WorldRenderer.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "horizon/constant/HorizonTiers.hpp"
#include "surface/visibility/fn/TransformResidentSurfaceRenderFrame.hpp"
#include "lighting/fn/EvaluateSkyLight.hpp"
#include "lighting/fn/EvaluateWorldFrameLighting.hpp"
#include "world/type/WorldRenderView.hpp"
#include "shadow/fn/ShadowCascadeBuilder.hpp"
#include "surface/color/type/CameraSubmergenceState.hpp"
#include <algorithm>
#include <glm/vector_relational.hpp>

namespace derivean::render::world {

bool WorldRenderer::drawWorld(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUTexture* colorTargetTexture,
    SDL_GPUTexture* depthTargetTexture,
    const glm::uvec2& viewportSizePixels,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const engine::world::SimulationWorldState& worldState,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPositionMeters,
    const glm::vec3& shadingDirectionUnit,
    float displayPixelScale
) const {
    orbitalGlobeDepthRecorded_ = false;
    if (commandBuffer == nullptr || colorTargetTexture == nullptr) {
        return false;
    }

    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = colorTargetTexture;
    colorTarget.clear_color = {0.015f, 0.014f, 0.022f, 1.0f};
    colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;
    const auto clearColorTarget = [&] {
        // SDL submits an acquired swapchain target for presentation. Initialize its color even if
        // the depth attachment was unavailable so a HUD pass may safely load this background.
        SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, nullptr);
        if (clearPass == nullptr) {
            return false;
        }
        SDL_EndGPURenderPass(clearPass);
        return true;
    };
    if (depthTargetTexture == nullptr) {
        return clearColorTarget();
    }
    if (horizonUploadCommandBuffer_ != nullptr && horizonUploadCommandBuffer_ != commandBuffer) {
        resolveHorizonSubmission(horizonUploadCommandBuffer_, false);
    }

    const bool isOrbitalGlobe = (worldState.activeViewMode == engine::camera::ViewMode::OrbitalGlobe);

    // Adaptive 3-tier watertight dual Delaunay planet cap so flying from ground level to 30,000 km space
    // always renders the entire visible planetary sphere seamlessly without cutoff (#107, #108):
    // - Tier 0 (alt <= 60 km): 25 deg cap, 1-to-16 subdivision (~15 m chord sag)
    // - Tier 1 (60 km < alt <= 400 km): 55 deg cap, 1-to-4 subdivision
    // - Tier 2 (alt > 400 km, orbital space): full 360 deg planet sphere, 1-to-1 Delaunay (~245k verts)
    const float cameraAltitudeMeters = std::max(0.0f, cameraPositionMeters.y);
    const std::uint32_t targetHorizonTier =
        (cameraAltitudeMeters > kHorizonCoarseAltitudeMeters) ? 2U : ((cameraAltitudeMeters > 60000.0f) ? 1U : 0U);
    const float localDomainsMaxAltitudeMeters =
        static_cast<float>(engine::gpu::gpuSurfaceLocalDomainsMaxAltitudeMeters);
    SDL_GPUBuffer* materialTableBuffer = gpuSimulationEngine.materialTableBuffer();
    const glm::uvec4 rigidSurfaceMaterialSlots = gpuSimulationEngine.rigidSurfaceMaterialSlots();
    const bool drawLocalSurfaceDomains =
        cameraAltitudeMeters <= localDomainsMaxAltitudeMeters && materialTableBuffer != nullptr;
    const auto surfaceFrame = transformResidentSurfaceRenderFrame(
        worldState, viewProjectionMatrix, cameraPositionMeters, isOrbitalGlobe
    );

    // Initialize the indirect draw before either the light-facing or the camera-facing quad pass.
    if (!isOrbitalGlobe && surfaceEmitQuadsPipeline_ != nullptr) {
        SDL_GPUCopyPass* resetPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (resetPass == nullptr) {
            return clearColorTarget();
        }
        resetIndirectQuadDraw(resetPass);
        SDL_GPUTransferBufferLocation submergenceResetSource{cameraSubmergenceResetTransferBuffer_, 0U};
        SDL_GPUBufferRegion submergenceResetDestination{
            cameraSubmergenceBuffer_, 0U, static_cast<std::uint32_t>(sizeof(CameraSubmergenceState))
        };
        SDL_UploadToGPUBuffer(resetPass, &submergenceResetSource, &submergenceResetDestination, false);
        recordHorizonGeometry(
            commandBuffer, gpuSimulationEngine, worldState, resetPass, targetHorizonTier,
            drawLocalSurfaceDomains, surfaceFrame.hasPendingSurfaceShift
        );
        SDL_EndGPUCopyPass(resetPass);
    }

    const WorldFrameLighting lighting = evaluateWorldFrameLighting(worldState, shadingDirectionUnit);
    const auto& skyLight = lighting.skyLight;

    // The terrain shader uses cascade visibility only for direct sunlight.
    const bool hasDirectSunlight = glm::any(glm::greaterThan(skyLight.sunDirect, glm::vec3{0.0f}));
    ShadowCascadeDrawPlan shadowPlan{};
    if (!isOrbitalGlobe && drawLocalSurfaceDomains && surfaceShadowPipeline_ != nullptr && hasDirectSunlight) {
        shadowPlan = buildShadowCascadeDrawPlan(
            surfaceFrame.residentSurfaceCameraPositionMeters,
            skyLight.sunDirectionEnu,
            surfaceFrame.residentGrainOriginEastMeters,
            surfaceFrame.residentGrainOriginNorthMeters,
            gpuSimulationEngine.domainShiftRemainderEastMeters(),
            gpuSimulationEngine.domainShiftRemainderNorthMeters(),
            static_cast<float>(worldState.planetConfiguration.planetRadiusMeters),
            static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters),
            horizonSeamPatchCache_.triangleCount
        );
    }
    // Culling the rendered D0 and D1 surfaces from the light preserves their cliffs and shared seam.
    constexpr std::uint32_t nearestCascadeDomainCount = 2U;
    if (shadowPlan.shadowsActive && !emitSurfaceQuads(
            commandBuffer, gpuSimulationEngine, worldState, materialTableBuffer, rigidSurfaceMaterialSlots,
            surfaceFrame.residentSurfaceCameraPositionMeters, shadowPlan.fragmentUniforms.lightViewProjectionMatrices[0],
            glm::vec4{skyLight.sunDirectionEnu, 1.0f}, nearestCascadeDomainCount
        )) {
        return clearColorTarget();
    }
    if (!recordWorldShadows(commandBuffer, gpuSimulationEngine, shadowPlan)) {
        return clearColorTarget();
    }

    if (!isOrbitalGlobe && drawLocalSurfaceDomains && surfaceEmitQuadsPipeline_ != nullptr) {
        if (shadowPlan.shadowsActive) {
            // The light pass has consumed its quads. Reuse the same buffers for the visible mesh.
            SDL_GPUCopyPass* resetPass = SDL_BeginGPUCopyPass(commandBuffer);
            if (resetPass == nullptr) {
                return clearColorTarget();
            }
            resetIndirectQuadDraw(resetPass);
            SDL_EndGPUCopyPass(resetPass);
        }
        if (!emitSurfaceQuads(
                commandBuffer, gpuSimulationEngine, worldState, materialTableBuffer, rigidSurfaceMaterialSlots,
                surfaceFrame.residentSurfaceCameraPositionMeters, surfaceFrame.residentSurfaceViewProjectionMatrix,
                glm::vec4{0.0f}, engine::gpu::gpuSurfaceDomainCount
            )) {
            return clearColorTarget();
        }
    }

    const WorldRenderView view{
        viewProjectionMatrix, cameraPositionMeters, shadingDirectionUnit, viewportSizePixels,
        surfaceFrame, cameraAltitudeMeters, displayPixelScale, targetHorizonTier, isOrbitalGlobe,
        drawLocalSurfaceDomains,
    };
    return recordWorldColor(
        commandBuffer, gpuSimulationEngine, worldState, colorTarget, depthTargetTexture,
        materialTableBuffer, view, shadowPlan, lighting
    ) || clearColorTarget();
}

} // namespace derivean::render::world
