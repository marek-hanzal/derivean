#pragma once
#include <SDL3/SDL_rect.h>
#include <cstdint>
#include <memory>
#include <optional>

namespace derivean::application {
struct PlanetFrame;

struct FrameIdentity {
    bool inspectorVisible = false;
    std::shared_ptr<const PlanetFrame> planet{};
    SDL_Rect viewport{};
    std::optional<double> frameMilliseconds{};
    std::optional<std::uint64_t> frameNumber{};
};

} // namespace derivean::application
