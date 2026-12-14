#pragma once
#include "spatial-index/schema/MatterSnapshot.hpp"
#include <cstdint>
#include <initializer_list>

namespace derivean::engine::refinement {
// These live snapshots can share a matter view or the same immutable field arrays.
[[nodiscard]] std::uint64_t retainedMatterBytes(std::initializer_list<const world::MatterSnapshot*> snapshots);
} // namespace derivean::engine::refinement
