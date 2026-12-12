#pragma once
#include "planet-checkpoint/schema/CheckpointOptions.hpp"
#include "planet/schema/PlanetMaterials.hpp"

#include <future>
#include <string>

namespace derivean::application {
struct CheckpointWrite {
    simulation::planet::CheckpointOptions options;
    std::future<std::shared_ptr<const simulation::planet::PlanetMaterials>> pending;
    std::uint64_t run{};
    std::uint64_t revision{};
    std::string error;
};
} // namespace derivean::application
