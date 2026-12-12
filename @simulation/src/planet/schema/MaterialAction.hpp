#pragma once

#include "planet/schema/MaterialTransfer.hpp"
#include <variant>

namespace derivean::simulation::planet {

struct VolumeCoarsening {
    std::uint32_t cellIndex{};
    double depthMeters{};
};

using MaterialAction = std::variant<MaterialTransfer, VolumeCoarsening>;

} // namespace derivean::simulation::planet
