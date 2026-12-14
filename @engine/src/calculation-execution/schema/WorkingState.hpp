#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <vector>

namespace derivean::engine::execution {
template <typename Continuation> struct WorkingState {
    std::vector<world::MaterialPointInput> points;
    Continuation continuation;
    // A spatial projection retains the full immutable view; the point projection uses points.
    world::MatterView matter{};
};
} // namespace derivean::engine::execution
