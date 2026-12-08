#include "input/service/OrbitalPointerPicking.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "input/pointer/fn/ApplyViewModePointerCapture.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "globe/type/GlobeRaycastHit.hpp"

#include <glm/matrix.hpp>

namespace derivean::application::input {
namespace {

engine::globe::GlobeRaycastHit planetDirection(const render::world::OrbitalGlobePickResult& result) {
    if (!result.position) {
        return {};
    }
    const auto& position = *result.position;
    return {true, simulation::math::normalizeVector({position.x, position.y, position.z})};
}

} // namespace

bool OrbitalPointerPicking::initialize(const render::device::GraphicsDevice& graphicsDevice) {
    return hoverPicker_.initialize(graphicsDevice) && landingPicker_.initialize(graphicsDevice);
}

void OrbitalPointerPicking::shutdown() noexcept {
    hoverPicker_.shutdown();
    landingPicker_.shutdown();
    presentedFrame_ = {};
}

void OrbitalPointerPicking::rememberPresentedDepth(
    SDL_GPUTexture* depth, glm::uvec2 sizePixels, const glm::mat4& viewProjection,
    std::uint64_t interactionGeneration
) noexcept {
    presentedFrame_ = depth != nullptr ? render::world::OrbitalGlobeDepthFrame{
        depth, sizePixels, glm::inverse(glm::dmat4(viewProjection))
    } : render::world::OrbitalGlobeDepthFrame{};
    presentedGeneration_ = interactionGeneration;
}

engine::globe::GlobeRaycastHit OrbitalPointerPicking::update(
    SDL_Window* window, engine::world::SimulationWorldState& world, DesktopInputState& input,
    const DesktopViewport& viewport
) {
    if (const auto completedHover = hoverPicker_.poll()) {
        finishedHoverHit_ = planetDirection(*completedHover);
        finishedHoverSize_ = submittedHoverSize_;
        finishedHoverGeneration_ = submittedHoverGeneration_;
    }
    const auto completedLanding = landingPicker_.poll();
    if (world.activeViewMode != engine::camera::ViewMode::OrbitalGlobe || world.cameraState.orbitalFlatMapEnabled) {
        input.orbitalLandingPointer.reset();
        finishedHoverHit_ = {};
        return {};
    }
    const auto generation = input.orbitalPointerGeneration;
    // A later click still waiting for submission supersedes the completed result.
    if (completedLanding && submittedLandingGeneration_ == generation && !input.orbitalLandingPointer) {
        const auto hit = planetDirection(*completedLanding);
        if (hit.hasValidHit) {
            engine::world::landAtPlanetDirection(world, hit.unitDirection);
            applyViewModePointerCapture(window, world.activeViewMode);
            input.orbitalLandingPointer.reset();
            return {};
        }
    }

    const glm::vec2 pointer = computeNormalizedDesktopPointerPosition(input, viewport);
    const glm::uvec2 viewportSize{viewport.pixelWidth, viewport.pixelHeight};
    if (presentedGeneration_ == generation && presentedFrame_.sizePixels == viewportSize) {
        if (input.orbitalLandingPointer && landingPicker_.submit(presentedFrame_, *input.orbitalLandingPointer)) {
            submittedLandingGeneration_ = generation;
            input.orbitalLandingPointer.reset();
        }
        if (hoverPicker_.submit(presentedFrame_, pointer)) {
            submittedHoverGeneration_ = generation;
            submittedHoverSize_ = viewportSize;
        }
    }
    const bool pointerInViewport = pointer.x >= 0.0f && pointer.x < 1.0f && pointer.y >= 0.0f && pointer.y < 1.0f;
    // Hover follows the latest finished sample while the next pixel is on the GPU.
    if (pointerInViewport && finishedHoverGeneration_ == generation && finishedHoverSize_ == viewportSize &&
        presentedGeneration_ == generation && presentedFrame_.texture != nullptr) {
        return finishedHoverHit_;
    }
    return {};
}

} // namespace derivean::application::input
