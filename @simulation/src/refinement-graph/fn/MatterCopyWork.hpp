#pragma once
#include "spatial-index/schema/MatterSnapshot.hpp"
#include <cstdint>

namespace derivean::simulation::refinement {
[[nodiscard]] inline std::uint64_t matterCopyWork(const world::MatterSnapshot& matter) {
    return matter.fields->extents.size() + matter.entries.size();
}
} // namespace derivean::simulation::refinement
