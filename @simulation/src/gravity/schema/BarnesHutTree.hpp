#pragma once
#include "gravity/schema/BarnesHutBody.hpp"
#include "gravity/schema/BarnesHutNode.hpp"
#include <cstdint>
#include <vector>

namespace derivean::simulation::gravity {
struct BarnesHutTree {
    std::vector<BarnesHutNode> nodes;
    std::vector<BarnesHutBody> bodies;
    // Contiguous Structure-of-Arrays leaf body storage enabling portable SIMD leaf evaluation.
    std::vector<double> bodyPositionsXMeters;
    std::vector<double> bodyPositionsYMeters;
    std::vector<double> bodyPositionsZMeters;
    std::vector<double> bodyMassesKilograms;
    std::vector<double> bodyGravitationalParameters;
    std::vector<double> bodyEquivalentRadiiMeters;
    std::vector<std::uint32_t> bodySourceIndices;
};
} // namespace derivean::simulation::gravity
