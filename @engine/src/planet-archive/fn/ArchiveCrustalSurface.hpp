#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetArchive {

// Losslessly encodes the authoritative L_surface 2D crustal state (4-layer stratigraphy, visco-plastic
// velocities, plastic damage, strain rate, radiating surface skin temperature, and volcanic lava fields).
[[nodiscard]] std::expected<std::vector<std::byte>, std::string> encodeCrustalSurfaceState(
    const simulation::crustalSurface::CrustalSurfaceState& crustalSurface);

// Decodes and strictly validates an archived L_surface crustal state matching expectedMantleSubdivisionLevel.
[[nodiscard]] std::expected<simulation::crustalSurface::CrustalSurfaceState, std::string> decodeCrustalSurfaceState(
    std::span<const std::byte> bytes, std::uint32_t expectedMantleSubdivisionLevel);

} // namespace derivean::engine::planetArchive
