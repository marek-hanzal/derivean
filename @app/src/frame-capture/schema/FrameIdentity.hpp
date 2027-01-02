#pragma once
#include <SDL3/SDL_rect.h>
#include <chrono>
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
    std::optional<std::chrono::steady_clock::time_point> commandBufferSubmittedTimestamp{};
    float paperWhiteLuminanceNits = 0.0f;
};

} // namespace derivean::application
