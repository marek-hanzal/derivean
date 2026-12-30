#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/schema/ArchetypeInstanceGpuRecord.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::render::archetypeInstances {

// Per-tile pre-bucketed micro-clutter GPU instance payload stored on CompiledTerrainTile so per-frame streaming
// across visible near-field tiles is a zero-branch memcpy grouped by category.
struct CompiledTileArchetypeInstances {
    std::vector<ArchetypeInstanceGpuRecord> records;
    std::array<std::uint32_t, archetypeInstanceCategoryCount> categoryOffsets{};
    std::array<std::uint32_t, archetypeInstanceCategoryCount> categoryCounts{};
    std::uint64_t contentSerial = 0U;

    [[nodiscard]] bool empty() const noexcept {
        return records.empty();
    }

    void clear() noexcept {
        records.clear();
        categoryOffsets = {};
        categoryCounts = {};
        contentSerial = 0U;
    }
};

} // namespace derivean::render::archetypeInstances
