#pragma once

#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <cstdint>
#include <optional>

namespace derivean::engine::surfaceExplorer {

struct SurfaceRelief {
    SurfaceVoxelColumn reference{};
    std::optional<PlanetarySurfaceRelief> planetaryCells{};
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t revision = 1U;
};

} // namespace derivean::engine::surfaceExplorer
