#pragma once

#include "globe/type/GlobeRaycastHit.hpp"
#include "world/service/OrbitalGlobePicker.hpp"

#include <cstdint>

namespace derivean::application::input {

struct DesktopInputState;
struct DesktopViewport;

} // namespace derivean::application::input

namespace derivean::engine::world { struct SimulationWorldState; }

namespace derivean::application::input {

// Keeps the projection of the displayed depth and lets landing bypass any pending hover readback.
class OrbitalPointerPicking {
public:
    bool initialize(const render::device::GraphicsDevice& graphicsDevice);
    void shutdown() noexcept;
    void rememberPresentedDepth(
        SDL_GPUTexture* depth, glm::uvec2 sizePixels, const glm::mat4& viewProjection,
        std::uint64_t interactionGeneration
    ) noexcept;
    [[nodiscard]] engine::globe::GlobeRaycastHit update(
        SDL_Window* window, engine::world::SimulationWorldState& world, DesktopInputState& input,
        const DesktopViewport& viewport
    );

private:
    render::world::OrbitalGlobePicker hoverPicker_;
    render::world::OrbitalGlobePicker landingPicker_;
    render::world::OrbitalGlobeDepthFrame presentedFrame_{};
    std::uint64_t presentedGeneration_ = 0;
    std::uint64_t submittedLandingGeneration_ = 0;
    std::uint64_t submittedHoverGeneration_ = 0;
    glm::vec2 submittedHoverPointer_{};
    std::uint64_t finishedHoverGeneration_ = 0;
    glm::vec2 finishedHoverPointer_{};
    engine::globe::GlobeRaycastHit finishedHoverHit_{};
};

} // namespace derivean::application::input
