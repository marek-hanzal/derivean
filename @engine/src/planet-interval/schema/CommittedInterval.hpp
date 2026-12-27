#pragma once

#include "planet-interval/schema/EndpointBalance.hpp"
#include "planet-interval/schema/Revision.hpp"

#include <cstddef>
#include <optional>

namespace derivean::engine::planetInterval {

struct CommittedInterval {
    Revision before;
    Revision after;
    std::size_t materialVolumesBefore = 0U;
    std::size_t materialVolumesAfter = 0U;
    std::optional<EndpointBalance> endpointBalance;
};

} // namespace derivean::engine::planetInterval
