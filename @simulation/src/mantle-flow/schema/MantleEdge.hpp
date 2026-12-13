#pragma once

#include <cstdint>

namespace derivean::simulation::planet {

// Each unordered pair of surface columns once, with reciprocal local face indices.
struct MantleEdge {
    std::uint32_t first{};
    std::uint32_t second{};
    unsigned firstSide{};
    unsigned secondSide{};

    bool operator==(const MantleEdge&) const = default;
};

} // namespace derivean::simulation::planet
