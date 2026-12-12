#pragma once

#include "world-face/schema/FacePart.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::world {

[[nodiscard]] std::vector<FacePart> faceParts(const WorldGrid& grid, const VolumePartition& partition,
                                              const VolumeAddress& address);

[[nodiscard]] std::array<std::uint32_t, 4> surfaceNeighbors(const WorldGrid& grid,
                                                            std::uint32_t surfaceCellIndex) noexcept;

} // namespace derivean::world
