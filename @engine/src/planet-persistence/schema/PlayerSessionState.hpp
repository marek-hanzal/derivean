#pragma once

#include "live-surface-time/constant/DayNightTimeScaleConstants.hpp"
#include "planet-persistence/schema/SurfaceEditDeltaRecord.hpp"
#include "planet-view/schema/View.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::engine::planetPersistence {

// Mutable player camera, 3D explorer position, and live 3D edit deltas stored separately from `.drvplanet`.
// Bound cryptographically to an immutable planet archive via `planetIdentityHash` and `checkpointStep`.
struct PlayerSessionState {
    std::array<std::uint8_t, 32> planetIdentityHash{};
    std::uint64_t checkpointStep = 0U;
    std::uint64_t snapshotRevision = 0U;
    planetView::View orbitalView{};
    bool inspectorVisible = false;
    bool surfaceActive = false;
    surfaceExplorer::SurfaceExplorer surfaceExplorer{};
    double surfaceCruiseMetersPerSecond = surfaceExplorer::flightMetersPerSecond;
    double surfaceLocalElapsedSeconds = 0.0;
    bool surfaceLiveTimePlaying = true;
    std::uint32_t surfaceDayNightTimeScalePreset =
        static_cast<std::uint32_t>(liveSurfaceTime::defaultDayNightTimeScalePreset);
    std::uint32_t surfaceFlashlightMode = 0U;
    std::vector<SurfaceEditDeltaRecord> liveSurfaceEditDeltas{};
};

} // namespace derivean::engine::planetPersistence
