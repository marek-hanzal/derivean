#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/MatterSnapshot.hpp"

namespace derivean::engine::execution {

template <typename Continuation> struct WorkingState {
    world::MaterialFields fields{};
    Continuation continuation{};
    world::MatterView matter{};
};

} // namespace derivean::engine::execution
