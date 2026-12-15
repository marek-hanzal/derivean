#pragma once

#include <cstdint>
#include <string_view>

namespace derivean::core::graph {

struct PlannedWake {
    std::uint32_t change;
    std::string_view recipient;
    bool operator==(const PlannedWake&) const = default;
};

} // namespace derivean::core::graph
