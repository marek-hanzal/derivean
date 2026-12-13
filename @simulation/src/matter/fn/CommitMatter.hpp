#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::simulation {
// Called by the simulation owner. Readers keep the immutable view they acquired at the last handoff.
[[nodiscard]] std::expected<void, std::string> commitMatter(world::MatterView& current,
                                                            std::span<const world::MaterialPointInput> input,
                                                            world::SpatialLayout layout);
} // namespace derivean::simulation
