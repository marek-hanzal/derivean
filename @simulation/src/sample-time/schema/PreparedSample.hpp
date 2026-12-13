#pragma once
#include "sample-time/schema/PhysicalInterval.hpp"
#include "sample-time/schema/SampleTime.hpp"

namespace derivean::simulation::time {
// Only publish after with the accepted matter and continuation of this complete root.
struct PreparedSample {
    PhysicalInterval physical;
    SampleTime after;

    bool operator==(const PreparedSample&) const = default;
};
} // namespace derivean::simulation::time
