// Cohesive D3 collar regression with GPU depth, shadow and probe readback across a live shift (263 lines).
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "surface/color/constant/LocalSurfaceColorDepth.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {
namespace {

namespace material = simulation::material;
constexpr std::uint32_t imageSide = 256U;
constexpr std::uint32_t centerPixel = (imageSide / 2U) * (imageSide + 1U);
constexpr std::uint32_t imageBytes = imageSide * imageSide * 4U;
constexpr glm::vec3 downwardRay{0.0f, -1.0f, 0.0f};
constexpr glm::vec3 screenUp{0.0f, 0.0f, 1.0f};
constexpr glm::vec3 originalEyeMeters{16288.0f, 4700.0f, 32.0f};
constexpr float nearPlaneMeters = 0.08f;
constexpr float farPlaneMeters = 2.0e7f;

struct SeamFrameSample {
    float heightMeters = 0.0f;
    int brightness = 0;
};

} // namespace

bool verifyResidentHorizonSeam(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.isSimulationPaused = true;
    worldState.cameraState.isWalkModeEnabled = false;
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    configuration.initialMeanTemperatureKelvin = 300.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;

    // Keep the 4 m motion well within a Delaunay face whose elevation varies in the east direction.
    const auto face = simulation::sphere::locateDelaunayBarycentric(worldState.planetGrid, {1.0, 0.0, 0.0});
    const auto& directions = worldState.planetGrid.cellDirections;
    const auto vertices = face.vertexCellIndices;
    using namespace simulation::math;
    const auto anchorDirection = normalizeVector(addVectors(
        addVectors(directions[vertices[0]], directions[vertices[1]]), directions[vertices[2]]
    ));
    worldState.surfaceAnchor = voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, anchorDirection);
    auto& planet = worldState.initialPlanetState;
    planet = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    planet.surfaceAtmosphericPressurePascals = 0.0;
    const double waterEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(300.0, material::MaterialIdentifier::Water);
    constexpr double testPlanetColumnDepthMeters = 1000.0;
    for (std::size_t cell = 0U; cell < directions.size(); ++cell) {
        const double eastMeters = computeDotProduct(directions[cell], worldState.surfaceAnchor.eastAxis) *
            configuration.planetRadiusMeters;
        planet.bedrockElevationMeters[cell] = configuration.referenceFluidDepthMeters - testPlanetColumnDepthMeters +
            std::clamp(eastMeters * 0.25, -7500.0, 7500.0);
        planet.fluidDepthMeters[cell] = testPlanetColumnDepthMeters;
        planet.depthTemperatureProduct[cell] = testPlanetColumnDepthMeters * waterEnthalpy;
        planet.temperatureKelvin[cell] = 300.0;
        planet.solidFraction[cell] = 0.0;
        planet.cellMaterialIdentifiers[cell] = material::MaterialIdentifier::Water;
    }
    worldState.currentPlanetState = planet;

    render::simulation::GpuSimulationEngine simulationEngine;
    render::world::WorldRenderer renderer;
    if (!simulationEngine.initialize(graphicsDevice, worldState) || !renderer.initialize(graphicsDevice)) {
        return false;
    }
    const float peridotite = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Peridotite));
    std::vector<gpu::GpuSurfaceCellState> surface(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domain = 0; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        gpu::GpuSurfaceCellState cell{};
        cell.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
        cell.depthTemperatureProduct = cell.fluidDepthMeters * 300.0f;
        cell.temperatureKelvin = 300.0f;
        cell.solidFraction = 1.0f;
        cell.gpuMaterialIndex = cell.thermodynamicMaterialIndex = peridotite;
        cell.thermalColumnDepthMeters = static_cast<float>(configuration.referenceFluidDepthMeters);
        std::fill_n(surface.begin() + domain * gpu::gpuSurfaceCellsPerDomain, gpu::gpuSurfaceCellsPerDomain, cell);
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(surface)) {
        return false;
    }

    auto* device = graphicsDevice.deviceHandle();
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
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture);
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depth(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture);
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, 2U * imageBytes, 0U
    };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseTransfer);
    if (!color || !depth || !download) {
        return false;
    }

    const auto projection = camera::computeReversedZProjectionMatrix(0.015f, 1.0f, nearPlaneMeters, farPlaneMeters);
    const auto capture = [&](glm::vec3 eyeMeters, SeamFrameSample& sample) {
        worldState.cameraState.surfacePositionMeters = eyeMeters;
        const auto matrix = projection * glm::lookAtRH(eyeMeters, eyeMeters + downwardRay, screenUp);
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        if (!renderer.drawWorld(
            commands, color.get(), depth.get(), {imageSide, imageSide}, simulationEngine, worldState,
            matrix, eyeMeters, glm::normalize(glm::vec3{1.0f, 0.35f, 0.02f})
        )) {
            SDL_CancelGPUCommandBuffer(commands);
            renderer.resolveHorizonSubmission(commands, false);
            return false;
        }
        auto* copyPass = SDL_BeginGPUCopyPass(commands);
        if (copyPass == nullptr) {
            SDL_CancelGPUCommandBuffer(commands);
            renderer.resolveHorizonSubmission(commands, false);
            return false;
        }
        SDL_GPUTextureRegion region{depth.get(), 0U, 0U, 0U, 0U, 0U, imageSide, imageSide, 1U};
        SDL_GPUTextureTransferInfo destination{download.get(), 0U, imageSide, imageSide};
        SDL_DownloadFromGPUTexture(copyPass, &region, &destination);
        region.texture = color.get();
        destination.offset = imageBytes;
        SDL_DownloadFromGPUTexture(copyPass, &region, &destination);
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
        const auto* pixels = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, download.get(), false));
        if (pixels == nullptr) {
            return false;
        }
        float reversedDepth = 0.0f;
        std::memcpy(&reversedDepth, pixels + centerPixel * 4U, sizeof(reversedDepth));
        const auto* colorPixel = pixels + imageBytes + centerPixel * 4U;
        sample.brightness = std::max({colorPixel[0], colorPixel[1], colorPixel[2]});
        SDL_UnmapGPUTransferBuffer(device, download.get());
        // The local surface color pass scales clip Z before writing depth.
        const float projectionDepth = reversedDepth / render::world::localSurfaceColorDepthScale;
        sample.heightMeters = eyeMeters.y - projection[3][2] / (projectionDepth + projection[2][2]);
        return reversedDepth > 0.0f && std::isfinite(sample.heightMeters);
    };

    const auto submitProbe = [&](glm::vec3 eyeMeters) {
        worldState.cameraState.surfacePositionMeters = eyeMeters;
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        simulationEngine.dispatchFrameSimulation(commands, worldState, 0.0, eyeMeters, downwardRay, false);
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        simulationEngine.trackSubmittedFence(fence, false, &worldState);
        if (fence == nullptr) {
            return false;
        }
        simulationEngine.pollCompletedReadbacks(worldState, true);
        const auto& probe = worldState.latestSurfaceProbeResult;
        return probe.hasCrosshairRaySample && probe.hitFoundFlag > 0.5f && probe.hitDomainIndex == 3.0f &&
            probe.probeAnchorGeneration == worldState.surfaceAnchorGeneration;
    };
    const auto curvedProbeHeightMeters = [&] {
        const auto& probe = worldState.latestSurfaceProbeResult;
        // The probe reports elevation above the spherical datum. D32 measures height in the local tangent frame.
        return static_cast<double>(probe.hitSurfaceHeightMeters) - voxel::computeSphericalCurvatureDropMeters(
            probe.hitEastMeters, probe.hitNorthMeters, configuration.planetRadiusMeters
        );
    };

    SeamFrameSample before;
    SeamFrameSample pending;
    SeamFrameSample shifted;
    // Both receivers are on the flat part of D3. The near receiver's sun ray intersects the raised collar.
    constexpr glm::vec3 shadowEyeMeters{11000.0f, originalEyeMeters.y, originalEyeMeters.z};
    constexpr glm::vec3 sunlitEyeMeters{8000.0f, originalEyeMeters.y, originalEyeMeters.z};
    SeamFrameSample shadowBefore;
    SeamFrameSample shadowPending;
    SeamFrameSample shadowShifted;
    SeamFrameSample sunlit;
    if (!capture(originalEyeMeters, before) || !capture(shadowEyeMeters, shadowBefore) ||
        !capture(sunlitEyeMeters, sunlit) || !submitProbe(originalEyeMeters)) {
        return false;
    }
    const double beforeProbeHeightMeters = curvedProbeHeightMeters();
    worldState.cameraState.surfacePositionMeters = {0.0f, 100.0f, 0.0f};
    world::moveSurfaceCameraAndReanchor(worldState, 4.0f, 0.0f, 0.0f);
    const double pendingShiftMeters = worldState.pendingGpuShiftEastMeters;
    const glm::vec3 displacement{static_cast<float>(pendingShiftMeters), 0.0f, 0.0f};
    const glm::vec3 shiftedEyeMeters = originalEyeMeters - displacement;
    if (pendingShiftMeters != 4.0 || !capture(shiftedEyeMeters, pending) ||
        !capture(shadowEyeMeters - displacement, shadowPending) ||
        !submitProbe(shiftedEyeMeters) || worldState.pendingGpuShiftEastMeters != 0.0 ||
        simulationEngine.activeRegionShiftCount() != 1U ||
        !capture(shiftedEyeMeters, shifted) || !capture(shadowEyeMeters - displacement, shadowShifted)) {
        return false;
    }
    const double shiftedProbeHeightMeters = curvedProbeHeightMeters();
    // Perspective depth and the probe's bilinear traversal sample different locations within the same 64 m quad.
    // Bound the offset and its change across the reanchor independently of the exact pending-frame check.
    const bool stableWhilePending = std::abs(before.heightMeters - pending.heightMeters) <= 0.01f;
    const bool stableAfterShift = std::abs(before.heightMeters - shifted.heightMeters) <= 0.10f;
    const bool consistentProbe = std::abs(beforeProbeHeightMeters - shiftedProbeHeightMeters) <= 0.10f &&
        std::abs(beforeProbeHeightMeters - before.heightMeters) <= 0.20f &&
        std::abs(shiftedProbeHeightMeters - shifted.heightMeters) <= 0.20f;
    const bool stableShadow = sunlit.brightness - shadowBefore.brightness >= 10 &&
        std::abs(shadowPending.brightness - shadowBefore.brightness) <= 2 &&
        std::abs(shadowShifted.brightness - shadowBefore.brightness) <= 2;
    std::printf(
        "[test-gpu] #275 D3 mesh before/pending/shifted %.5f/%.5f/%.5f m; probe %.5f/%.5f m (%s)\n",
        before.heightMeters, pending.heightMeters, shifted.heightMeters, beforeProbeHeightMeters, shiftedProbeHeightMeters,
        stableWhilePending && stableAfterShift && consistentProbe ? "PASS" : "FAIL"
    );
    std::printf(
        "[test-gpu] #275 D3 shadow before/pending/shifted %d/%d/%d vs sunlit %d (%s)\n",
        shadowBefore.brightness, shadowPending.brightness, shadowShifted.brightness, sunlit.brightness,
        stableShadow ? "PASS" : "FAIL"
    );
    return stableWhilePending && stableAfterShift && consistentProbe && stableShadow;
}

} // namespace derivean::application::test
