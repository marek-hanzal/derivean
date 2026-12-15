#pragma once

#include "matter/schema/MatterSnapshot.hpp"

namespace derivean::engine::execution {

// The only revision number is matter->fields->revision.
template <typename Time, typename Continuation> struct CommittedSample {
    world::MatterView matter;
    Time time;
    Continuation continuation;
};

} // namespace derivean::engine::execution
