#pragma once

#include "world-voxel/schema/VoxelProbe.hpp"

#include "planet-checkpoint/schema/CheckpointOptions.hpp"
#include "planet/schema/MaterialTransfer.hpp"
#include "planet/schema/PlanetConfiguration.hpp"
#include "time/schema/SimulationClock.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <optional>
#include <vector>

namespace derivean::simulation::query {

struct PlanetQuery {
    planet::PlanetConfiguration configuration;
    planet::CheckpointOptions checkpoint;
    std::vector<time::SimulationClock> targets;
    std::uint32_t surfaceCellIndex = 0;
    std::optional<world::Vector3Double> direction;
    double depthMeters = 0.0;
    unsigned horizontalRefinements = 0;
    unsigned depthRefinements = 0;
    world::VoxelProbe voxel{};
    std::optional<planet::MaterialTransfer> transfer;
    std::optional<std::uint64_t> historyPortionIdentifier;
};

} // namespace derivean::simulation::query
