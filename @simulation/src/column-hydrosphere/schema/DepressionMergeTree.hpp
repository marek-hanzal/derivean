#pragma once

#include "column-hydrosphere/schema/DepressionTreeNode.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnHydrosphere {

// Complete deterministic spherical depression hierarchy over unloaded bedrock elevation (Barnes, Callaghan & Wickert
// 2020), storing ascending cell order, steepest-descent leaf pit routing, and k-ary saddle merge nodes.
struct DepressionMergeTree {
    std::vector<double> unloadedElevationMeters;
    std::vector<std::uint32_t> sortedCellIndices;
    std::vector<std::uint32_t> downslopeReceiverCellIndices;
    std::vector<std::uint32_t> leafPitCellIndices;
    std::vector<std::uint32_t> cellOwnerNodeIndices;
    std::vector<std::uint32_t> pitCellToLeafNodeIndices;
    std::vector<DepressionTreeNode> nodes;
    std::vector<std::uint32_t> childNodeIndices;
};

} // namespace derivean::simulation::columnHydrosphere
