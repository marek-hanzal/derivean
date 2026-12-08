#include "input/service/OrbitalPointerPicking.hpp"

#include "input/fn/DesktopInputHandler.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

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
        finishedHoverPointer_ = submittedHoverPointer_;
        finishedHoverGeneration_ = submittedHoverGeneration_;
    }
    const auto completedLanding = landingPicker_.poll();
    if (world.activeViewMode != engine::camera::ViewMode::OrbitalGlobe || world.cameraState.orbitalFlatMapEnabled) {
        input.orbitalLandingPointer.reset();
        return {};
    }
    const auto generation = input.orbitalPointerGeneration;
    if (completedLanding && submittedLandingGeneration_ == generation) {
        const auto hit = planetDirection(*completedLanding);
        if (hit.hasValidHit) {
            engine::world::landAtPlanetDirection(world, hit.unitDirection);
            applyViewModePointerCapture(window, world.activeViewMode);
            input.orbitalLandingPointer.reset();
            return {};
        }
    }

    const glm::vec2 pointer{input.pointerNormalizedX, input.pointerNormalizedY};
    if (presentedGeneration_ == generation && presentedFrame_.sizePixels == glm::uvec2(viewport.pixelWidth, viewport.pixelHeight)) {
        if (input.orbitalLandingPointer && landingPicker_.submit(presentedFrame_, *input.orbitalLandingPointer)) {
            submittedLandingGeneration_ = generation;
            input.orbitalLandingPointer.reset();
        }
        if (hoverPicker_.submit(presentedFrame_, pointer)) {
            submittedHoverGeneration_ = generation;
            submittedHoverPointer_ = pointer;
        }
    }
    return finishedHoverGeneration_ == generation && finishedHoverPointer_ == pointer ? finishedHoverHit_
                                                                                         : engine::globe::GlobeRaycastHit{};
}

} // namespace derivean::application::input
