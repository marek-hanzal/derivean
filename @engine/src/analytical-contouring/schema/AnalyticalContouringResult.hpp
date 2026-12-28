#pragma once

#include "dual-contouring/schema/DualContouringMesh.hpp"

#include <cstdint>

namespace derivean::engine::analyticalContouring {

// Result of Band A analytical-plane Hermite sampling and quadric-error-function Dual Contouring extraction.
struct AnalyticalContouringResult {
    dualContouring::DualContouringMesh mesh{};
    double maximumQuadricResidualSquareMeters = 0.0;
    std::uint32_t analyticalEdgeCrossingCount = 0U;
    std::uint32_t activeCellCount = 0U;
};

} // namespace derivean::engine::analyticalContouring
