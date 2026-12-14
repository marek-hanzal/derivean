#pragma once
#include "terrain-surface/schema/SurfaceTile.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::engine::terrainDetail {
// False selects the native S09b builder. True includes proven empty and buried tiles.
[[nodiscard]] std::expected<bool, std::string> projectPlane(SurfaceTile& tile, SurfaceGeometry& projection,
                                                            std::stop_token cancellation);
} // namespace derivean::engine::terrainDetail
