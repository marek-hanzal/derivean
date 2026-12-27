#pragma once

#include "sample-time/schema/SampleTime.hpp"

#include <cstdint>

namespace derivean::engine::planetInterval {

struct Revision {
    std::uint64_t runIdentity;
    std::uint64_t revision;
    simulation::time::SampleTime time;

    bool operator==(const Revision&) const = default;
};

} // namespace derivean::engine::planetInterval
