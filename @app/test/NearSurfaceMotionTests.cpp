// Cohesive offscreen surface regression for material-driven motion, geometry seams, and anchor-stable shading (328 lines).
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "surface/color/constant/LocalSurfaceColorDepth.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {
namespace {

namespace material = simulation::material;
using Pixels = std::vector<std::uint8_t>;

constexpr std::uint32_t imageSide = 512U;
constexpr std::uint32_t imageBytes = imageSide * imageSide * 4U;

struct RenderedFrame {
    Pixels colors;
    std::vector<float> depths;
};

std::size_t countChangedPixels(const Pixels& before, const Pixels& after) {
    std::size_t changed = 0U;
    for (std::size_t pixel = 0U; pixel < before.size(); pixel += 4U) {
        const int channelDifference = std::max({
            std::abs(int(before[pixel]) - after[pixel]),
            std::abs(int(before[pixel + 1U]) - after[pixel + 1U]),
            std::abs(int(before[pixel + 2U]) - after[pixel + 2U]),
        });
        changed += channelDifference > 2;
    }
    return changed;
}

std::size_t countMovedDepthPixels(const RenderedFrame& before, const RenderedFrame& after) {
    std::size_t changed = 0U;
    for (std::size_t pixel = 0U; pixel < before.depths.size(); ++pixel) {
        changed += std::abs(before.depths[pixel] - after.depths[pixel]) > 1.0e-6f;
    }
    return changed;
}

} // namespace

bool verifyNearSurfaceMotion(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = material::MaterialIdentifier::Water;
    configuration.initialMeanTemperatureKelvin = 300.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    auto& initialPlanet = worldState.initialPlanetState;
    initialPlanet = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    std::ranges::fill(initialPlanet.bedrockElevationMeters, 0.0);
    std::ranges::fill(initialPlanet.fluidDepthMeters, configuration.referenceFluidDepthMeters);
    worldState.currentPlanetState = initialPlanet;
    worldState.currentPlanetState.surfaceAtmosphericPressurePascals = 101325.0;

    render::simulation::GpuSimulationEngine simulationEngine;
    render::world::WorldRenderer renderer;
    if (!simulationEngine.initialize(graphicsDevice, worldState) || !renderer.initialize(graphicsDevice)) {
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
    const auto releaseBuffer = [device](SDL_GPUTransferBuffer* buffer) { SDL_ReleaseGPUTransferBuffer(device, buffer); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture);
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depth(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture);
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, 2U * imageBytes, 0U};
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseBuffer)> transfer(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseBuffer);
    if (!color || !depth || !transfer) {
        return false;
    }

    const glm::vec3 viewDirection = glm::normalize(glm::vec3{0.52f, -0.29f, -0.8f});
    const glm::vec3 sunDirection = glm::normalize(glm::vec3{-0.5f, 0.83f, -0.29f});
    const auto projection = camera::computeReversedZProjectionMatrix(0.90f, 1.0f, 0.08f, 2.0e7f);
    const auto captureFrame = [&](glm::vec3 eye, glm::vec3 direction, glm::vec3 up, RenderedFrame& frame) {
        worldState.cameraState.surfacePositionMeters = eye;
        const auto matrix = projection * glm::lookAtRH(eye, eye + direction, up);
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        renderer.drawWorld(commands, color.get(), depth.get(), {imageSide, imageSide}, simulationEngine, worldState, matrix, eye, sunDirection);
        auto* copyPass = SDL_BeginGPUCopyPass(commands);
        if (copyPass == nullptr) {
            SDL_CancelGPUCommandBuffer(commands);
            renderer.resolveHorizonSubmission(commands, false);
            return false;
        }
        SDL_GPUTextureRegion source{};
        source.texture = color.get();
        source.w = source.h = imageSide;
        source.d = 1U;
        SDL_GPUTextureTransferInfo destination{transfer.get(), 0U, imageSide, imageSide};
        SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
        source.texture = depth.get();
        destination.offset = imageBytes;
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
        const auto* bytes = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, transfer.get(), false));
        if (bytes == nullptr) {
            return false;
        }
        frame.colors.assign(bytes, bytes + imageBytes);
        frame.depths.resize(imageSide * imageSide);
        std::memcpy(frame.depths.data(), bytes + imageBytes, imageBytes);
        // Keep the motion threshold and ray agreement in the test camera's original projection.
        for (float& depth : frame.depths) {
            depth /= render::world::localSurfaceColorDepthScale;
        }
        SDL_UnmapGPUTransferBuffer(device, transfer.get());
        return true;
    };
    const auto capture = [&](glm::vec3 eye, RenderedFrame& frame) {
        return captureFrame(eye, viewDirection, glm::vec3{0.0f, 0.0f, 1.0f}, frame);
    };

    std::vector<gpu::GpuSurfaceCellState> surface(gpu::gpuSurfaceTotalCellCount);
    const auto installSurface = [&](material::MaterialIdentifier materialIdentifier, float displacementMeters) {
        const bool isWater = materialIdentifier == material::MaterialIdentifier::Water;
        const bool isRigid = materialIdentifier == material::MaterialIdentifier::Granite;
        const float materialIndex = static_cast<float>(material::computeGpuMaterialTableIndex(materialIdentifier));
        const float specificEnthalpy = static_cast<float>(material::computeSpecificEnthalpyEquivalentKelvin(300.0, materialIdentifier));
        for (std::uint32_t domain = 0U; domain < gpu::gpuSurfaceDomainCount; ++domain) {
            const float spacing = gpu::gpuSurfaceDomainSpacingMeters[domain];
            const float referenceDepth = gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
            for (std::uint32_t index = 0U; index < gpu::gpuSurfaceCellsPerDomain; ++index) {
                const std::uint32_t east = index % gpu::gpuSurfaceDomainDimension;
                const float eastMeters = (static_cast<float>(east) + 0.5f - gpu::gpuSurfaceDomainHalfDimension) * spacing;
                const bool nearPatch = domain == 0U && eastMeters >= 0.0f && eastMeters < 4.0f;
                const bool sandySeamPatch = !isWater && !isRigid &&
                    domain <= 1U && eastMeters >= 30.75f && eastMeters < 38.0f;
                const bool affected = nearPatch || sandySeamPatch;
                const float displacement = affected ? displacementMeters : 0.0f;
                auto& cell = surface[domain * gpu::gpuSurfaceCellsPerDomain + index];
                cell = {};
                cell.bedrockElevationMeters = isWater ? 0.0f : displacement;
                cell.fluidDepthMeters = referenceDepth + (isWater ? displacement : 0.0f);
                cell.depthTemperatureProduct = cell.fluidDepthMeters * specificEnthalpy;
                cell.temperatureKelvin = 300.0f;
                cell.solidFraction = isRigid ? 1.0f : 0.0f;
                cell.gpuMaterialIndex = materialIndex;
                cell.thermodynamicMaterialIndex = materialIndex;
                cell.thermalColumnDepthMeters = static_cast<float>(configuration.referenceFluidDepthMeters);
            }
        }
        return simulationEngine.uploadSurfaceStatesBlocking(surface);
    };

    constexpr glm::vec3 nearEye{-0.20f, 0.30f, 0.55f};
    RenderedFrame atOneMillimeter, atSixMillimeters, atTenMillimeters;
    const auto compareThreeHeights = [&](material::MaterialIdentifier materialIdentifier, const char* label, bool shouldMoveContinuously) {
        if (!installSurface(materialIdentifier, 0.001f) || !capture(nearEye, atOneMillimeter) ||
            !installSurface(materialIdentifier, 0.006f) || !capture(nearEye, atSixMillimeters) ||
            !installSurface(materialIdentifier, 0.010f) || !capture(nearEye, atTenMillimeters)) {
            return false;
        }
        const std::size_t firstColorChange = countChangedPixels(atOneMillimeter.colors, atSixMillimeters.colors);
        const std::size_t secondColorChange = countChangedPixels(atSixMillimeters.colors, atTenMillimeters.colors);
        const std::size_t firstDepthChange = countMovedDepthPixels(atOneMillimeter, atSixMillimeters);
        const std::size_t secondDepthChange = countMovedDepthPixels(atSixMillimeters, atTenMillimeters);
        // A flat water step can move in depth while keeping the same pixel color.
        // The sand profile also changes while the light and grain respond to its geometry.
        const bool sandShadingChanged = materialIdentifier != material::MaterialIdentifier::Sand || firstColorChange > 500U;
        const bool passed = secondDepthChange > 500U && sandShadingChanged &&
            (shouldMoveContinuously ? firstDepthChange > 500U : firstDepthChange < 50U);
        std::printf("[test-gpu] #244 %s: %s | changed color %zu/%zu and depth %zu/%zu pixels across 1, 6 and 10 mm\n",
            label, passed ? "PASS" : "FAIL", firstColorChange, secondColorChange, firstDepthChange, secondDepthChange);
        return passed;
    };
    const bool waterMoved = compareThreeHeights(material::MaterialIdentifier::Water, "near water", true);
    const bool blocksPreserved = compareThreeHeights(material::MaterialIdentifier::Granite, "rigid rock", false);
    const bool nearSandMoved = compareThreeHeights(material::MaterialIdentifier::Sand, "near sand", true);

    // Both sides of the transition carry the same physical sandy uplift profile across D0 and D1.
    constexpr std::array<glm::vec3, 2> seamEyes{glm::vec3{31.75f, 0.30f, 0.55f}, glm::vec3{32.25f, 0.30f, 0.55f}};
    std::array<RenderedFrame, seamEyes.size()> sandBefore;
    if (!installSurface(material::MaterialIdentifier::Sand, 0.001f)) {
        return false;
    }
    for (std::size_t index = 0; index < seamEyes.size(); ++index) {
        if (!capture(seamEyes[index], sandBefore[index])) {
            return false;
        }
    }
    if (!installSurface(material::MaterialIdentifier::Sand, 0.006f)) {
        return false;
    }
    bool sandMoved = true;
    for (std::size_t index = 0; index < seamEyes.size(); ++index) {
        RenderedFrame sandAfter;
        if (!capture(seamEyes[index], sandAfter)) {
            return false;
        }
        const std::size_t changed = countMovedDepthPixels(sandBefore[index], sandAfter);
        sandMoved = sandMoved && changed > 500U;
        std::printf("[test-gpu] #244 sand LOD at %.2f m east: %s | changed depth pixels 1 to 6 mm: %zu\n",
            seamEyes[index].x, changed > 500U ? "PASS" : "FAIL", changed);
    }

    if (!installSurface(material::MaterialIdentifier::Sand, 0.0f)) {
        return false;
    }
    constexpr std::uint32_t center = gpu::gpuSurfaceDomainHalfDimension;
    const float graniteIndex = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Granite));
    const float graniteEnthalpy = static_cast<float>(
        material::computeSpecificEnthalpyEquivalentKelvin(300.0, material::MaterialIdentifier::Granite)
    );
    for (std::uint32_t north = 0U; north < gpu::gpuSurfaceDomainDimension; ++north) {
        for (std::uint32_t east = 0U; east < gpu::gpuSurfaceDomainDimension; ++east) {
            auto& cell = surface[north * gpu::gpuSurfaceDomainDimension + east];
            cell.bedrockElevationMeters = north == center + 1U ? 0.0f : 1.0f;
            if (east >= center) {
                cell.depthTemperatureProduct = cell.fluidDepthMeters * graniteEnthalpy;
                cell.solidFraction = 1.0f;
                cell.gpuMaterialIndex = cell.thermodynamicMaterialIndex = graniteIndex;
            }
        }
    }
    // At this latitude the sand corner is below 0.75 m while the adjacent rigid top is at 1 m.
    // The center ray is horizontal and must hit the tapering riser on the plane x = 0.
    constexpr glm::vec3 wallEye{-0.30f, 0.75f, -0.105f};
    constexpr glm::vec3 wallDirection{1.0f, 0.0f, 0.0f};
    constexpr glm::vec3 wallUp{0.0f, 1.0f, 0.0f};
    RenderedFrame wallFrame;
    if (!simulationEngine.uploadSurfaceStatesBlocking(surface) || !captureFrame(wallEye, wallDirection, wallUp, wallFrame)) {
        return false;
    }
    const auto wallClip = projection * glm::lookAtRH(wallEye, wallEye + wallDirection, wallUp) *
        glm::vec4{0.0f, wallEye.y, wallEye.z, 1.0f};
    const float expectedWallDepth = wallClip.z / wallClip.w;
    const float actualWallDepth = wallFrame.depths[(imageSide / 2U) * imageSide + imageSide / 2U];
    const bool mixedWallSealed = std::abs(actualWallDepth - expectedWallDepth) < 1.0e-5f;
    std::printf("[test-gpu] #244 mixed rigid and sandy edge: %s | reversed depth %.8f expected %.8f\n",
        mixedWallSealed ? "PASS" : "FAIL", actualWallDepth, expectedWallDepth);

    if (!installSurface(material::MaterialIdentifier::Granite, 0.0f)) {
        return false;
    }
    // At this height the image sees the flat D0 plane. A shift by two D0 cells leaves its
    // geometry identical, so committing the shift only changes the frame used to draw it.
    constexpr glm::vec3 grainEye{0.25f, 2.0f, 0.50f};
    const glm::vec3 grainDirection = glm::normalize(glm::vec3{0.27f, -0.78f, -0.56f});
    const auto captureGrain = [&](glm::dvec2 origin, glm::dvec2 pendingShift, glm::vec3 eye, RenderedFrame& frame) {
        worldState.surfaceAnchor.grainOriginEastMeters = origin.x;
        worldState.surfaceAnchor.grainOriginNorthMeters = origin.y;
        worldState.pendingGpuShiftEastMeters = pendingShift.x;
        worldState.pendingGpuShiftNorthMeters = pendingShift.y;
        return captureFrame(eye, grainDirection, wallUp, frame);
    };
    bool grainStable = true;
    for (const auto& shift : std::array{glm::dvec2{0.25, 0.0}, glm::dvec2{0.0, -0.25}}) {
        const glm::dvec2 originalOrigin = shift.x != 0.0 ? glm::dvec2{4095.875, 13.0} : glm::dvec2{9.0, -4095.875};
        const glm::vec3 shiftedEye = grainEye - glm::vec3{static_cast<float>(shift.x), 0.0f, -static_cast<float>(shift.y)};
        RenderedFrame original, pending, committed, differentSite;
        if (!captureGrain(originalOrigin, {}, grainEye, original) ||
            !captureGrain(originalOrigin + shift, shift, shiftedEye, pending) ||
            !captureGrain(originalOrigin + shift, {}, shiftedEye, committed) ||
            !captureGrain(originalOrigin + glm::dvec2{17.125, -9.625}, {}, grainEye, differentSite)) {
            return false;
        }
        const std::size_t changedPending = countChangedPixels(original.colors, pending.colors);
        const std::size_t changedCommitted = countChangedPixels(original.colors, committed.colors);
        const std::size_t changedAtDifferentSite = countChangedPixels(original.colors, differentSite.colors);
        const std::size_t covered = static_cast<std::size_t>(std::ranges::count_if(
            original.depths, [](float distance) { return distance > 0.0f; }
        ));
        // A two-code-value threshold ignores small raster and shading roundoff on either backend.
        // The shifted-site control proves the scene is sensitive to grain phase.
        constexpr std::size_t pixelCount = imageSide * imageSide;
        const bool sameSite = changedPending < pixelCount / 100 && changedCommitted < pixelCount / 100;
        const bool informativeScene = covered == pixelCount && changedAtDifferentSite > pixelCount / 4;
        const bool passed = sameSite && informativeScene;
        std::printf(
            "[test-gpu] #307 %s wrap: pending=%zu committed=%zu different-site=%zu covered=%zu/%zu (%s)\n",
            shift.x != 0.0 ? "positive east" : "negative north", changedPending, changedCommitted,
            changedAtDifferentSite, covered, pixelCount, passed ? "PASS" : "FAIL"
        );
        grainStable = grainStable && passed;
    }
    return waterMoved && blocksPreserved && nearSandMoved && sandMoved && mixedWallSealed && grainStable;
}

} // namespace derivean::application::test
