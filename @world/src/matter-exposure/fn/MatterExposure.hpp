#pragma once
#include "local-intersection/schema/LocalMatterVolume.hpp"
#include "matter-exposure/schema/LocalMatterBoundary.hpp"
#include <span>

namespace derivean::world {
[[nodiscard]] LocalMatterBoundary localMatterBoundary(std::span<const LocalMatterVolume> volumes, SpaceBox region);

[[nodiscard]] double clippedExposure(const ExposedMatterSurface& surface, SpaceBox planetBox, SpaceBox localBox);
} // namespace derivean::world
