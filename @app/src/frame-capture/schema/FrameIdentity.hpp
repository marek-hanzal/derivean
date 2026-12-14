#pragma once
#include <memory>

namespace derivean::application {
struct PlanetFrame;

struct FrameIdentity {
    bool inspectorVisible = false;
    std::shared_ptr<const PlanetFrame> planet;
};

} // namespace derivean::application
