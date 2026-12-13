#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::execution {
// The only revision number is matter->fields->revision.
template <typename Time, typename Continuation> struct CommittedSample {
    world::MatterView matter;
    Time time;
    Continuation continuation;
};
} // namespace derivean::engine::execution
