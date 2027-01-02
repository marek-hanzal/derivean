#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "planet-tour-verifier/schema/ResolvedTourStopPose.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace derivean::application::planetTour {

// Deterministically resolves all 10 Planet Tour stops (Pole, Equator, 5km Summit, Canyon, Coastline, Underwater Reef,
// Deep Night, Arid Desert, Glacial Icefield, Prismatic Basalt Cliffs) against the committed planet snapshot.
[[nodiscard]] std::expected<std::vector<ResolvedTourStopPose>, std::string> resolvePlanetTourStops(
    const engine::planetRun::Snapshot& snapshot, const engine::surfaceExplorer::SurfaceRelief& relief,
    std::uint64_t astronomySeed);

} // namespace derivean::application::planetTour
