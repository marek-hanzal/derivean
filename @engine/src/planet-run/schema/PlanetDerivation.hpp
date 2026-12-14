#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstddef>
#include <memory>
#include <stop_token>
#include <vector>

namespace derivean::engine::planetRun {
struct PlanetDerivation {
    world::MatterView source;
    std::shared_ptr<const std::vector<std::size_t>> layerByPoint;
    double bindingEnergyJoules{};
    std::stop_token cancellation;
};
} // namespace derivean::engine::planetRun
