#pragma once

#include <cstdint>
#include <span>

namespace derivean::world {

struct WorldGrid;
struct LavaLobe;

// Add one compact footprint to all its angular owners in equivalent volume.
[[nodiscard]] bool distributeLavaVolume(const WorldGrid& grid, const LavaLobe& lobe,
                                        std::span<const std::uint32_t> cells, std::span<double> volumes);

} // namespace derivean::world
