// Rendering and crosshair probes share one offscreen fixture for first-hit and liquid geometry checks (328 lines).
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "SurfaceProbeIntersectionTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "surface/color/constant/LocalSurfaceColorDepth.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {

bool verifySurfaceProbeIntersections(const render::device::GraphicsDevice& graphicsDevice) {
    namespace gpu = engine::gpu;
    namespace material = simulation::material;
    constexpr auto water = material::MaterialIdentifier::Water;
    constexpr float temperatureKelvin = 300.0f;
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);
    world.isSimulationPaused = true;
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = water;
    configuration.initialMeanTemperatureKelvin = temperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    auto& planet = world.initialPlanetState;
    planet = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    std::ranges::fill(planet.bedrockElevationMeters, 0.0);
    std::ranges::fill(planet.fluidDepthMeters, configuration.referenceFluidDepthMeters);
    world.currentPlanetState = planet;

    render::simulation::GpuSimulationEngine simulation;
    render::world::WorldRenderer renderer;
    if (!simulation.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        return false;
    }

    const float materialIndex = static_cast<float>(material::computeGpuMaterialTableIndex(water));
    const float enthalpy = static_cast<float>(material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, water));
    std::vector<gpu::GpuSurfaceCellState> surface(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domain = 0U; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        gpu::GpuSurfaceCellState column{};
        column.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
        column.temperatureKelvin = temperatureKelvin;
        column.depthTemperatureProduct = column.fluidDepthMeters * enthalpy;
        column.gpuMaterialIndex = materialIndex;
        column.thermodynamicMaterialIndex = materialIndex;
        column.thermalColumnDepthMeters = static_cast<float>(configuration.referenceFluidDepthMeters);
        std::fill_n(surface.begin() + domain * gpu::gpuSurfaceCellsPerDomain, gpu::gpuSurfaceCellsPerDomain, column);
    }
    if (!simulation.uploadSurfaceStatesBlocking(surface)) {
        return false;
    }

    auto* device = graphicsDevice.deviceHandle();
    // An odd viewport places the middle pixel center exactly on the crosshair ray.
    constexpr std::uint32_t imageSide = 65U;
    constexpr std::uint32_t transferRowPixels = 128U;
    SDL_GPUTextureCreateInfo colorInformation{};
    colorInformation.type = SDL_GPU_TEXTURETYPE_2D;
    colorInformation.format = graphicsDevice.swapchainFormat();
    colorInformation.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorInformation.width = colorInformation.height = imageSide;
    colorInformation.layer_count_or_depth = colorInformation.num_levels = 1U;
    colorInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    auto depthInformation = colorInformation;
    depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* transfer) { SDL_ReleaseGPUTransferBuffer(device, transfer); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture
    );
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depth(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture
    );
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, transferRowPixels * imageSide * sizeof(float), 0U
    };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> transfer(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseTransfer
    );
    if (!color || !depth || !transfer) {
        return false;
    }

    const auto captureRenderedHit = [&](const glm::vec3& origin, const glm::vec3& direction, glm::vec3& hit) {
        const auto projection = engine::camera::computeReversedZProjectionMatrix(0.55f, 1.0f, 0.08f, 2.0e7f);
        const auto viewProjection = projection * glm::lookAtRH(origin, origin + direction, glm::vec3{0.0f, 0.0f, -1.0f});
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        const bool drawn = renderer.drawWorld(
            commands, color.get(), depth.get(), {imageSide, imageSide}, simulation, world,
            viewProjection, origin, {0.0f, 1.0f, 0.0f}
        );
        auto* copyPass = drawn ? SDL_BeginGPUCopyPass(commands) : nullptr;
        if (copyPass == nullptr) {
            SDL_CancelGPUCommandBuffer(commands);
            renderer.resolveHorizonSubmission(commands, false);
            return false;
        }
        SDL_GPUTextureRegion source{};
        source.texture = depth.get();
        source.w = source.h = imageSide;
        source.d = 1U;
        const SDL_GPUTextureTransferInfo destination{transfer.get(), 0U, transferRowPixels, imageSide};
        SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
        SDL_EndGPUCopyPass(copyPass);
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        renderer.resolveHorizonSubmission(commands, fence != nullptr);
        if (fence == nullptr) {
            return false;
        }
        const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
        if (!finished) {
            return false;
        }
        const auto* pixels = static_cast<const float*>(SDL_MapGPUTransferBuffer(device, transfer.get(), false));
        if (pixels == nullptr) {
            return false;
        }
        const float reversedDepth = pixels[(imageSide / 2U) * transferRowPixels + imageSide / 2U];
        SDL_UnmapGPUTransferBuffer(device, transfer.get());
        if (reversedDepth <= 0.0f) {
            return false;
        }
        const float projectionDepth = reversedDepth / render::world::localSurfaceColorDepthScale;
        const glm::vec4 position = glm::inverse(viewProjection) * glm::vec4{0.0f, 0.0f, projectionDepth, 1.0f};
        hit = glm::vec3(position) / position.w;
        return true;
    };

    const auto submitProbe = [&](const glm::vec3& origin, const glm::vec3& direction) {
        world.cameraState.surfacePositionMeters = origin;
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        if (!simulation.beginFrameSubmission(commands, world)) {
            SDL_CancelGPUCommandBuffer(commands);
            simulation.trackSubmittedFence(nullptr, false, &world);
            return false;
        }
        simulation.dispatchFrameSimulation(commands, world, 0.0, origin, direction, false);
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        simulation.trackSubmittedFence(fence, false, &world);
        if (fence == nullptr) {
            return false;
        }
        simulation.pollCompletedReadbacks(world, true);
        const auto& probe = simulation.latestProbeResult();
        const glm::vec3 recordedOrigin{probe.probeRayOriginX, probe.probeRayOriginY, probe.probeRayOriginZ};
        const glm::vec3 recordedDirection{probe.probeRayDirX, probe.probeRayDirY, probe.probeRayDirZ};
        constexpr float metadataTolerance = 1.0e-5f;
        return probe.hasCrosshairRaySample && probe.hasRayMetadata &&
            probe.probeAnchorGeneration == world.surfaceAnchorGeneration &&
            glm::length(recordedOrigin - origin) < metadataTolerance &&
            glm::length(recordedDirection - direction) < metadataTolerance;
    };

    constexpr glm::vec3 underWater{0.105f, -1.0f, 0.029f};
    constexpr glm::vec3 aboveWater{0.105f, 1.0f, 0.029f};
    constexpr glm::vec3 justUnderWater{0.105f, -0.02f, 0.029f};
    constexpr glm::vec3 justAboveWater{0.105f, 0.02f, 0.029f};
    constexpr glm::vec3 verticalUp{0.0f, 1.0f, 0.0f};
    constexpr glm::vec3 verticalDown{0.0f, -1.0f, 0.0f};
    // Allow two millimeters for D32 unprojection, curved mesh tessellation, and ray bisection.
    constexpr float positionToleranceMeters = 0.002f;
    const auto verifyHit = [&](const char* description, const glm::vec3& origin, const glm::vec3& direction) {
        world.cameraState.surfacePositionMeters = origin;
        glm::vec3 renderedHit{};
        if (!captureRenderedHit(origin, direction, renderedHit) || !submitProbe(origin, direction)) {
            std::fprintf(stderr, "[test-gpu] FAILED (#345 %s): raster or probe readback\n", description);
            return false;
        }
        const auto& probe = simulation.latestProbeResult();
        const glm::vec3 probeHit{probe.hitEastMeters, probe.hitSurfaceHeightMeters, -probe.hitNorthMeters};
        const float errorMeters = glm::length(renderedHit - probeHit);
        const bool passed = probe.hitFoundFlag > 0.5f && errorMeters < positionToleranceMeters &&
            glm::dot(probeHit - origin, direction) > 0.0f;
        std::printf(
            "[test-gpu] #345 %s: hit=%.0f raster=%.6f m probe=%.6f m position error=%.6f m (%s)\n",
            description, probe.hitFoundFlag, glm::length(renderedHit - origin), glm::length(probeHit - origin),
            errorMeters, passed ? "PASS" : "FAIL"
        );
        return passed;
    };
    bool passed = verifyHit("vertical from below", underWater, verticalUp);
    passed = verifyHit("vertical from above", aboveWater, verticalDown) && passed;
    passed = verifyHit("near vertical from below", justUnderWater, verticalUp) && passed;
    passed = verifyHit("near vertical from above", justAboveWater, verticalDown) && passed;
    passed = verifyHit("near oblique from below", justUnderWater, {0.6f, 0.8f, 0.0f}) && passed;
    passed = verifyHit("near oblique from above", justAboveWater, {0.6f, -0.8f, 0.0f}) && passed;
    passed = verifyHit("oblique from above", aboveWater, {0.6f, -0.8f, 0.0f}) && passed;
    passed = verifyHit("oblique below coarse water", {39.105f, -1.0f, 0.029f}, {0.6f, 0.8f, 0.0f}) && passed;

    struct MissCase {
        const char* description;
        glm::vec3 origin;
        glm::vec3 direction;
    };
    for (const auto& miss : std::array{
        MissCase{"vertical away below water", underWater, verticalDown},
        MissCase{"oblique away below water", underWater, {0.6f, -0.8f, 0.0f}}
    }) {
        const bool missed = submitProbe(miss.origin, miss.direction) && simulation.latestProbeResult().hitFoundFlag < 0.5f;
        std::printf("[test-gpu] #345 %s: %s\n", miss.description, missed ? "PASS" : "FAIL");
        passed = missed && passed;
    }

    // Exercise the same fresh, matching ray consumed by the desktop Shift+click action.
    world.cameraState.surfaceYawRadians = std::atan2(0.6f, 0.0f);
    world.cameraState.surfacePitchRadians = std::asin(0.8f);
    const auto direction = engine::camera::computeSurfaceForwardDirection(world.cameraState);
    const bool obliqueHit = verifyHit("oblique from below", underWater, direction);
    const auto probe = simulation.latestProbeResult();
    const bool teleported = obliqueHit && engine::player::teleportPlayerToCrosshairTarget(world) &&
        !world.pendingCrosshairTeleport && world.cameraState.surfacePositionMeters.y > 0.0f &&
        std::abs(world.cameraState.surfacePositionMeters.x - probe.hitEastMeters) < positionToleranceMeters;
    std::printf("[test-gpu] #345 Shift+click: east travel %.6f m (%s)\n",
        world.cameraState.surfacePositionMeters.x - underWater.x, teleported ? "PASS" : "FAIL");
    const auto verifyDetailedHit = [&](const char* description, const glm::vec3& origin, const glm::vec3& direction,
                                       float expectedColumnDepthMeters, float expectedTemperatureKelvin,
                                       float expectedMaterialIndex) {
        world.cameraState.surfacePositionMeters = origin;
        glm::vec3 renderedHit{};
        if (!captureRenderedHit(origin, direction, renderedHit) || !submitProbe(origin, direction)) {
            std::fprintf(stderr, "[test-gpu] #346 %s: raster or probe readback failed\n", description);
            return false;
        }
        const auto& hit = simulation.latestProbeResult();
        const glm::vec3 probeHit{hit.hitEastMeters, hit.hitSurfaceHeightMeters, -hit.hitNorthMeters};
        const float errorMeters = glm::length(renderedHit - probeHit);
        const bool matches = hit.hitFoundFlag > 0.5f && hit.hitDomainIndex == 0.0f &&
            errorMeters < positionToleranceMeters &&
            std::abs(hit.fluidDepthMeters - expectedColumnDepthMeters) < 1.0e-5f &&
            hit.temperatureKelvin == expectedTemperatureKelvin && hit.gpuMaterialIndex == expectedMaterialIndex;
        std::printf(
            "[test-gpu] #346 %s: raster %.6f m, probe %.6f m, error %.6f m, column %.6f m at %.1f K (%s)\n",
            description, renderedHit.y, probeHit.y, errorMeters, hit.fluidDepthMeters, hit.temperatureKelvin,
            matches ? "PASS" : "FAIL"
        );
        return matches;
    };
    passed = verifyDetailedHit("flat control", aboveWater, verticalDown, 4.0f, temperatureKelvin, materialIndex) && passed;
    constexpr auto center = gpu::gpuSurfaceDomainHalfDimension;
    constexpr auto spacing = gpu::gpuSurfaceDomainSpacingMeters[0];
    for (std::uint32_t north = center - 2U; north <= center + 2U; ++north) {
        for (std::uint32_t east = center - 2U; east <= center + 2U; ++east) {
            const auto offset = static_cast<std::int32_t>(east) - static_cast<std::int32_t>(center);
            auto& column = surface[flatSurfaceIndex(0U, east, north)];
            column.fluidDepthMeters = 4.0f + (static_cast<float>(offset) + 0.5f) * spacing;
            column.temperatureKelvin = 300.0f + 2.0f * static_cast<float>(offset);
            column.depthTemperatureProduct = column.fluidDepthMeters * static_cast<float>(
                material::computeSpecificEnthalpyEquivalentKelvin(column.temperatureKelvin, water)
            );
        }
    }
    if (!simulation.uploadSurfaceStatesBlocking(surface)) {
        return false;
    }
    passed = verifyDetailedHit("slope inside cell", aboveWater, verticalDown, 4.0625f, 300.0f, materialIndex) && passed;
    passed = verifyDetailedHit("slope at east edge", {0.125f, 1.0f, 0.029f}, verticalDown, 4.1875f, 302.0f, materialIndex) && passed;
    passed = verifyDetailedHit("slope oblique from below", {-0.21f, -0.3f, 0.029f},
                                 {0.6f, 0.8f, 0.0f}, 4.0625f, 300.0f, materialIndex) && passed;
    passed = verifyDetailedHit("oblique start between flat and rendered heights", {0.105f, 0.085f, 0.029f},
                                 {0.6f, 0.8f, 0.0f}, 4.1875f, 302.0f, materialIndex) && passed;
    auto& northeastColumn = surface[flatSurfaceIndex(0U, center + 1U, center + 1U)];
    northeastColumn.fluidDepthMeters += 0.75f;
    northeastColumn.depthTemperatureProduct = northeastColumn.fluidDepthMeters * static_cast<float>(
        material::computeSpecificEnthalpyEquivalentKelvin(northeastColumn.temperatureKelvin, water)
    );
    if (!simulation.uploadSurfaceStatesBlocking(surface)) {
        return false;
    }
    passed = verifyDetailedHit("nonplanar quad southeast triangle", {0.08f, 1.0f, -0.05f},
                                 verticalDown, 4.0625f, 300.0f, materialIndex) && passed;
    passed = verifyDetailedHit("nonplanar quad northwest triangle", {0.05f, 1.0f, -0.08f},
                                 verticalDown, 4.0625f, 300.0f, materialIndex) && passed;
    // The ray stays 6.5 cm above the underlying slope. The raised corner puts the diagonal
    // above the ray, so both triangle crossings lie between entry and exit of this same cell.
    passed = verifyDetailedHit("oblique first crossing before the diagonal", {0.10f, 0.165f, -0.025f},
                                 glm::normalize(glm::vec3{-1.0f, -1.0f, -1.0f}), 4.0625f, 300.0f, materialIndex) && passed;
    const auto bedrock = material::MaterialIdentifier::Bedrock;
    const float bedrockMaterialIndex = static_cast<float>(material::computeGpuMaterialTableIndex(bedrock));
    for (std::uint32_t north = center - 2U; north <= center + 2U; ++north) {
        for (std::uint32_t east = center - 2U; east <= center + 2U; ++east) {
            auto& column = surface[flatSurfaceIndex(0U, east, north)];
            column.fluidDepthMeters = 0.0f;
            column.temperatureKelvin = temperatureKelvin;
            column.depthTemperatureProduct = 0.0f;
            column.solidFraction = 1.0f;
            column.gpuMaterialIndex = column.thermodynamicMaterialIndex = bedrockMaterialIndex;
            // D0 uses a 1 mm geometric depth floor even when the column is dry.
            column.bedrockElevationMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[0] - 0.001f +
                (east > center ? 2.0f * spacing : 0.0f);
        }
    }
    if (!simulation.uploadSurfaceStatesBlocking(surface)) {
        return false;
    }
    passed = verifyDetailedHit("low side of rigid step", {0.124f, 1.0f, 0.029f},
                              verticalDown, 0.0f, temperatureKelvin, bedrockMaterialIndex) && passed;
    passed = verifyDetailedHit("high side of rigid step", {0.126f, 1.0f, 0.029f},
                              verticalDown, 0.0f, temperatureKelvin, bedrockMaterialIndex) && passed;
    return passed && teleported;
}

} // namespace derivean::application::test
