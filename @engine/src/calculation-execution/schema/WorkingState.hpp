#pragma once
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <vector>

namespace derivean::engine::execution {
template <typename Continuation> struct WorkingState {
    std::vector<world::MaterialPointInput> points;
    Continuation continuation;
    // The local refinement graph retains the immutable affine view instead of a uniform point projection.
    world::MatterView matter{};
};
} // namespace derivean::engine::execution
