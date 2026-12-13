#pragma once

#include <cstdint>
#include <span>

namespace derivean::world {

struct WorldGrid;
struct LavaLobe;

// Add the forward sector to the distinct angular owners of its outer cap.
[[nodiscard]] bool distributeSectorVolume(const WorldGrid& grid, const LavaLobe& lobe,
                                          std::span<const std::uint32_t> cells, std::span<double> volumes);

} // namespace derivean::world
