#pragma once
#include "sample-time/schema/ExactSeconds.hpp"

namespace derivean::simulation::time {
struct PhysicalInterval {
    ExactSeconds beginSeconds;
    ExactSeconds durationSeconds;

    bool operator==(const PhysicalInterval&) const = default;
};
} // namespace derivean::simulation::time
