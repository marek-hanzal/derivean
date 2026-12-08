// Cohesive rendered-depth fixture for relief, one-pixel readback, inspection, and desktop landing (323 lines).
#include "OrbitalGlobePickingTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "camera/type/CameraState.hpp"
#include "input/service/OrbitalPointerPicking.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/service/WorldRenderer.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/matrix.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr glm::uvec2 imageSize{512U, 384U};
constexpr float aspectRatio = static_cast<float>(imageSize.x) / imageSize.y;
constexpr float nearPlane = 0.08f;
constexpr float farPlane = 400000.0f;
constexpr auto probeRow = imageSize.y / 2U + 17U;
constexpr auto imageBytes = imageSize.x * imageSize.y * sizeof(float);

struct CapturedGlobe {
    render::world::OrbitalGlobeDepthFrame frame;
    glm::mat4 viewProjection;
    std::vector<float> depths;
};

glm::vec2 pixelCenter(std::uint32_t column, std::uint32_t row) {
    return (glm::vec2(column, row) + 0.5f) / glm::vec2(imageSize);
}

engine::camera::CameraRay rayThrough(const engine::camera::CameraState& camera, std::uint32_t column) {
    const auto pixel = pixelCenter(column, probeRow);
    return engine::camera::computeCameraRayFromNormalizedScreen(
        camera, engine::camera::ViewMode::OrbitalGlobe, aspectRatio, pixel.x, pixel.y
    );
}

// Independent check from the camera ray and the scalar reversed-depth projection equation.
glm::dvec3 positionAtDepth(const engine::camera::CameraRay& ray, float depth) {
    const double range = static_cast<double>(farPlane) - nearPlane;
    const double forwardDistance = (farPlane * static_cast<double>(nearPlane) / range) /
        (depth + static_cast<double>(nearPlane) / range);
    const glm::dvec3 eye(ray.origin);
    const glm::dvec3 direction(ray.directionUnit);
    return eye + direction * (forwardDistance / glm::dot(glm::normalize(-eye), direction));
}

bool hitsOldSphere(const engine::camera::CameraRay& ray) {
    const auto projectedDistance = glm::dot(ray.origin, ray.directionUnit);
    const auto radius = engine::globe::orbitalGlobeRenderRadius;
    return projectedDistance < 0.0f &&
        projectedDistance * projectedDistance >= glm::dot(ray.origin, ray.origin) - radius * radius;
}

bool captureGlobe(
    const render::device::GraphicsDevice& graphics, engine::world::SimulationWorldState& world,
    CapturedGlobe& output, SDL_GPUTexture* colorTexture, SDL_GPUTexture* depthTexture,
    SDL_GPUTransferBuffer* transfer
) {
    render::simulation::GpuSimulationEngine simulation;
    render::world::WorldRenderer renderer;
    if (!simulation.initialize(graphics, world) || !renderer.initialize(graphics)) {
        return false;
    }
    using namespace engine::camera;
    output.viewProjection = computeReversedZProjectionMatrix(world.cameraState.verticalFieldOfViewRadians,
        aspectRatio, nearPlane, farPlane) * computeCameraViewMatrix(world.cameraState, world.activeViewMode);
    auto* device = graphics.deviceHandle();
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (commands == nullptr) {
        return false;
    }
    if (!renderer.drawWorld(commands, colorTexture, depthTexture, imageSize, simulation, world, output.viewProjection,
            computeActiveCameraPosition(world.cameraState, world.activeViewMode), glm::vec3{1.0f, 0.0f, 0.0f}) ||
        !renderer.orbitalGlobeDepthRecorded()) {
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
    SDL_GPUTextureRegion source{};
    source.texture = depthTexture;
    source.w = imageSize.x;
    source.h = imageSize.y;
    source.d = 1U;
    SDL_GPUTextureTransferInfo destination{};
    destination.transfer_buffer = transfer;
    destination.pixels_per_row = imageSize.x;
    destination.rows_per_layer = imageSize.y;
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
    const auto* pixels = static_cast<const float*>(SDL_MapGPUTransferBuffer(device, transfer, false));
    if (pixels == nullptr) {
        return false;
    }
    output.depths.assign(pixels, pixels + imageSize.x * imageSize.y);
    SDL_UnmapGPUTransferBuffer(device, transfer);
    output.frame = {depthTexture, imageSize, glm::inverse(glm::dmat4(output.viewProjection))};
    return true;
}

bool testDesktopSelection(
    const render::device::GraphicsDevice& graphics, engine::world::SimulationWorldState& world,
    const CapturedGlobe& capture, std::uint32_t column, const glm::dvec3& expectedDirection, bool shouldHit
) {
    input::OrbitalPointerPicking picker;
    if (!picker.initialize(graphics)) {
        return false;
    }
    input::DesktopViewport viewport{
        static_cast<int>(imageSize.x / 2U), static_cast<int>(imageSize.y / 2U), imageSize.x, imageSize.y
    };
    input::DesktopInputState state{};
    ui::DiagnosticHud hud;
    auto* window = graphics.windowHandle();
    picker.rememberPresentedDepth(capture.frame.texture, imageSize, capture.viewProjection, state.orbitalPointerGeneration);
    const auto coordinates = pixelCenter(column, probeRow);
    auto* device = graphics.deviceHandle();
    const auto update = [&] { return picker.update(window, world, state, viewport); };
    const auto movePointer = [&](const glm::vec2& position) {
        SDL_Event event{};
        event.motion.type = SDL_EVENT_MOUSE_MOTION;
        event.motion.windowID = SDL_GetWindowID(window);
        event.motion.x = position.x * viewport.windowWidth;
        event.motion.y = position.y * viewport.windowHeight;
        input::handleDesktopEvent(event, window, hud, world, state, viewport, 0.0);
    };
    const auto queueClick = [&](glm::vec2 click) {
        for (const SDL_EventType eventType : {SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_EVENT_MOUSE_BUTTON_UP}) {
            SDL_Event event{};
            event.button.type = eventType;
            event.button.windowID = SDL_GetWindowID(window);
            event.button.button = SDL_BUTTON_LEFT;
            event.button.x = click.x * viewport.windowWidth;
            event.button.y = click.y * viewport.windowHeight;
            input::handleDesktopEvent(event, window, hud, world, state, viewport, 0.0);
        }
    };
    const auto earlierPixel = pixelCenter(imageSize.x / 2U, probeRow);
    movePointer(earlierPixel);
    static_cast<void>(update());
    if (!SDL_WaitForGPUIdle(device)) {
        return false;
    }
    movePointer(coordinates);
    // Moving before the previous readback is consumed must keep its visible hit until the new sample arrives.
    if (!update().hasValidHit) {
        std::fprintf(stderr, "[test-148] moving the pointer discarded the completed visible hover\n");
        return false;
    }
    if (shouldHit) {
        // Two different valid clicks before the first result is consumed. The later one owns landing.
        queueClick(earlierPixel);
        static_cast<void>(update());
        if (!SDL_WaitForGPUIdle(device)) {
            return false;
        }
    }
    queueClick(coordinates);
    if (!state.orbitalLandingPointer || world.pendingSurfaceTransition.pendingRegionSwitch) {
        return false;
    }
    static_cast<void>(update());
    if (world.pendingSurfaceTransition.pendingRegionSwitch || !SDL_WaitForGPUIdle(device)) {
        std::fprintf(stderr, "[test-148] an earlier click superseded a newer click\n");
        return false;
    }
    auto reportHit = update();
    const auto direction = world.pendingSurfaceTransition.targetAnchor.anchorDirection;
    if (shouldHit) {
        // A successful landing returns before publishing hover. Read the next report over the same visible pixel.
        static_cast<void>(update());
        if (!SDL_WaitForGPUIdle(device)) {
            return false;
        }
        reportHit = update();
    }
    const auto report = engine::world::buildFrameDiagnosticReport(world, {}, aspectRatio,
        coordinates.x, coordinates.y, 60.0, 0.0, reportHit);
    const glm::dvec3 landingDirection{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    const glm::dvec3 hoverDirection{reportHit.unitDirection.coordinateX, reportHit.unitDirection.coordinateY,
        reportHit.unitDirection.coordinateZ};
    const bool correctLanding = world.pendingSurfaceTransition.pendingRegionSwitch == shouldHit &&
        (!shouldHit || glm::length(landingDirection - expectedDirection) < 2.0e-5);
    const bool correctHover = report.hasInspectedPlanetCell == shouldHit &&
        (!shouldHit || glm::length(hoverDirection - expectedDirection) < 2.0e-5);
    SDL_Event leave{};
    leave.window.type = SDL_EVENT_WINDOW_MOUSE_LEAVE;
    leave.window.windowID = SDL_GetWindowID(window);
    input::handleDesktopEvent(leave, window, hud, world, state, viewport, 0.0);
    const bool clearedHover = !update().hasValidHit;
    if (!clearedHover) {
        std::fprintf(stderr, "[test-148] leaving the window kept the previous hover\n");
    }
    std::printf("[test-148] desktop pixel %u,%u landing=%d hover=%d %s\n", column, probeRow,
        world.pendingSurfaceTransition.pendingRegionSwitch, report.hasInspectedPlanetCell,
        correctLanding && correctHover && clearedHover ? "PASS" : "FAIL");
    return correctLanding && correctHover && clearedHover;
}

} // namespace

bool verifyOrbitalGlobePicking(const render::device::GraphicsDevice& graphics) {
    auto* device = graphics.deviceHandle();
    SDL_GPUTextureCreateInfo colorInformation{};
    colorInformation.type = SDL_GPU_TEXTURETYPE_2D;
    colorInformation.format = graphics.swapchainFormat();
    colorInformation.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorInformation.width = imageSize.x;
    colorInformation.height = imageSize.y;
    colorInformation.layer_count_or_depth = colorInformation.num_levels = 1U;
    colorInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    auto depthInformation = colorInformation;
    depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const auto releaseTransfer = [device](SDL_GPUTransferBuffer* transfer) {
        SDL_ReleaseGPUTransferBuffer(device, transfer);
    };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture);
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> depth(
        SDL_CreateGPUTexture(device, &depthInformation), releaseTexture);
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, imageBytes, 0U};
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> transfer(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseTransfer);
    if (!color || !depth || !transfer) {
        return false;
    }
    render::world::OrbitalGlobePicker picker;
    if (!picker.initialize(graphics)) {
        return false;
    }

    for (const double reliefMeters : {4000.0, -4000.0}) {
        auto world = engine::world::createInitialSimulationWorld(42ULL);
        world.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        world.cameraState.orbitalFlatMapEnabled = false;
        world.cameraState.orbitalUnlitEnabled = true;
        world.cameraState.orbitalDistanceUnits = 26.0f;
        world.cameraState.orbitalAzimuthRadians = 0.0f;
        world.cameraState.orbitalElevationRadians = 0.0f;
        auto& planet = world.initialPlanetState;
        for (auto& elevation : planet.bedrockElevationMeters) {
            elevation = reliefMeters;
        }
        for (auto& depthMeters : planet.fluidDepthMeters) {
            depthMeters = world.planetConfiguration.referenceFluidDepthMeters;
        }
        world.currentPlanetState = planet;
        CapturedGlobe capture{};
        if (!captureGlobe(graphics, world, capture, color.get(), depth.get(), transfer.get())) {
            return false;
        }
        const auto row = capture.depths.data() + probeRow * imageSize.x;
        auto lastHitColumn = imageSize.x - 1U;
        while (lastHitColumn > 0U && row[lastHitColumn] == 0.0f) {
            --lastHitColumn;
        }
        if (lastHitColumn <= imageSize.x / 2U || lastHitColumn >= imageSize.x - 1U) {
            return false;
        }
        const auto outsideColumn = lastHitColumn + 1U;
        const auto differingColumn = reliefMeters > 0.0 ? lastHitColumn : outsideColumn;
        if (hitsOldSphere(rayThrough(world.cameraState, differingColumn)) != (reliefMeters < 0.0)) {
            std::fprintf(stderr, "[test-148] fixture must disagree with old sphere at relief=%+.0f m\n", reliefMeters);
            return false;
        }
        const auto expectedEdge = positionAtDepth(rayThrough(world.cameraState, lastHitColumn), row[lastHitColumn]);
        if (!picker.submit(capture.frame, pixelCenter(lastHitColumn, probeRow)) || !SDL_WaitForGPUIdle(device)) {
            return false;
        }
        const auto edge = picker.poll();
        const double expectedRadius = engine::globe::orbitalGlobeRenderRadius + reliefMeters * 0.000032;
        if (!edge || !edge->position || glm::length(*edge->position - expectedEdge) >= 2.0e-5 ||
            std::abs(glm::length(*edge->position) - expectedRadius) > 0.002) {
            std::fprintf(stderr, "[test-148] depth projection disagrees at relief=%+.0f m\n", reliefMeters);
            return false;
        }
        std::printf("[test-148] relief=%+.0f m edge=%u radius=%.6f expected=%.6f position error=%.8f PASS\n",
            reliefMeters, lastHitColumn, glm::length(*edge->position), expectedRadius,
            glm::length(*edge->position - expectedEdge));
        if (!testDesktopSelection(graphics, world, capture, outsideColumn, {}, false) ||
            !testDesktopSelection(graphics, world, capture, lastHitColumn, glm::normalize(expectedEdge), true)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
