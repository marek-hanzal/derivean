#pragma once
#include "refinement-graph/schema/RefinementInputs.hpp"
#include <cstddef>
#include <memory>
#include <span>
#include <vector>

namespace derivean::engine::planetRun {
inline constexpr std::size_t compositionInterfaceOwners = 2;
inline constexpr std::size_t maximumAddedCompositionPoints = compositionInterfaceOwners * 3;
inline constexpr double maximumChildVolumeFraction = 0.75;

// The point limit reserves the worst-case subdivision of both incident owners together.
[[nodiscard]] simulation::refinement::RefinementRequestLaw compositionRefinement(
    const world::MatterView& source, std::span<const std::size_t> layerByPoint, std::size_t pointLimit);
[[nodiscard]] simulation::refinement::RefinementRequestLaw compositionRefinement(
    const world::MatterView& source, std::shared_ptr<const std::vector<std::size_t>> layerByPoint,
    std::size_t pointLimit);
} // namespace derivean::engine::planetRun
