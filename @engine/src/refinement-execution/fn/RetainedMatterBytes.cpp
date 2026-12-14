#include "refinement-execution/fn/RetainedMatterBytes.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-index/schema/MatterSnapshot.hpp"
#include <algorithm>
#include <cstdint>
#include <initializer_list>
#include <ranges>

namespace derivean::engine::refinement {
std::uint64_t retainedMatterBytes(std::initializer_list<const world::MatterSnapshot*> snapshots) {
    std::uint64_t bytes = 0;
    for (auto current = snapshots.begin(); current != snapshots.end(); ++current) {
        const auto* snapshot = *current;
        const auto preceding = std::ranges::subrange(snapshots.begin(), current);
        if (std::ranges::find(preceding, snapshot) != preceding.end()) {
            continue;
        }
        bytes += world::indexStorageBytes(*snapshot);
        if (std::ranges::none_of(preceding, [&](const auto* earlier) {
                return earlier->fields == snapshot->fields;
            })) {
            bytes += world::materialStorageBytes(*snapshot->fields);
        }
    }
    return bytes;
}
} // namespace derivean::engine::refinement
