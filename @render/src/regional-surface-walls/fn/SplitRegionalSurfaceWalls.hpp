#pragma once

#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"
#include "regional-surface-walls/schema/WallExternalCornerElevation.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::render::world {

// IEEE-754 binary32 monotone corner key matching coincident wall endpoints without rounding.
[[nodiscard]] std::uint64_t computeWallCornerOrderKey(float eastMeters, float southMeters) noexcept;

// Splits shared vertical wall endpoints in place on self-contained 3-word wall records.
void splitChunkSurfaceWalls(std::vector<glm::vec4>& wallWords,
                            std::span<const WallExternalCornerElevation> externalElevations = {});

// Splits wall endpoints on a regional geometry scratch batch.
void splitRegionalSurfaceWalls(RegionalSurfaceGeometry& geometry);

} // namespace derivean::render::world
