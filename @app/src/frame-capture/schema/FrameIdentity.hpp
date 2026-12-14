#pragma once
#include <SDL3/SDL_rect.h>
#include <memory>

namespace derivean::application {
struct PlanetFrame;

struct FrameIdentity {
    bool inspectorVisible = false;
    std::shared_ptr<const PlanetFrame> planet{};
    SDL_Rect viewport{};
};

} // namespace derivean::application
