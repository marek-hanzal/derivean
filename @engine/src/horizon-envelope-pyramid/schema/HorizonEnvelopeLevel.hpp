#pragma once

#include "horizon-envelope-pyramid/schema/HorizonEnvelopeCell.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::horizonEnvelopePyramid {

// One power-of-two reduction level of the resident Band C wide-region horizon envelope pyramid.
struct HorizonEnvelopeLevel {
    std::uint32_t levelIndex = 0U;
    std::uint32_t gridSideCells = 0U;
    double cellSpacingMeters = 0.0;
    std::vector<HorizonEnvelopeCell> cells;
};

} // namespace derivean::engine::horizonEnvelopePyramid
