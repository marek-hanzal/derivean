#pragma once
#include "local-intersection/schema/LocalMatterVolume.hpp"

namespace derivean::world {
[[nodiscard]] LocalMatterVolume localMatterVolume(std::uint32_t point, const MaterialVolume& volume, SpaceBox bounds,
                                                  Vector3Double originMeters);

[[nodiscard]] double intersectLocalMatter(const LocalMatterVolume& prepared, const MaterialVolume& volume,
                                          SpaceBox planetBox, SpaceBox localBox);
} // namespace derivean::world
