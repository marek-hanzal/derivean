#pragma once
#include <cstddef>

namespace derivean::simulation::magma::inserts {
struct InsertContact {
    std::size_t stock;
    std::size_t host;
    std::size_t layoutIndex;
    bool otherSide;
    double pressurePascals{};
    double sweepCubicMeters{};
};
} // namespace derivean::simulation::magma::inserts
