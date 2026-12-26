#pragma once

#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapBuildOptions.hpp"

#include <algorithm>
#include <cstddef>
#include <thread>

namespace derivean::application {

[[nodiscard]] inline std::size_t computePreparationWorkerThreadCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 4U, 1U, 2U);
}

[[nodiscard]] inline bool completedSatisfiesBuildOptions(
    const render::world::PlanetSurfaceMap* surfaceMap,
    const render::world::PlanetSurfaceMapBuildOptions& required) noexcept {
    if (surfaceMap == nullptr) {
        return false;
    }
    const bool requireFullRelief = render::world::buildOptionsRequireFullProcessRelief(required);
    if (requireFullRelief && !surfaceMap->hasFullProcessRelief) {
        return false;
    }
    if (required.buildAllDiagnosticLayers) {
        return surfaceMap->allDiagnosticLayersBuilt;
    }
    return render::world::isPlanetSurfaceMapViewReady(*surfaceMap, required.activeOverlayMode,
                                                      required.activeVectorOverlayMode, requireFullRelief);
}

[[nodiscard]] inline bool requestSatisfiesBuildOptions(
    const render::world::PlanetSurfaceMapBuildOptions& candidate,
    const render::world::PlanetSurfaceMapBuildOptions& required) noexcept {
    if (render::world::buildOptionsRequireFullProcessRelief(required) &&
        !render::world::buildOptionsRequireFullProcessRelief(candidate)) {
        return false;
    }
    if (candidate.buildAllDiagnosticLayers) {
        return true;
    }
    if (required.buildAllDiagnosticLayers) {
        return false;
    }
    return candidate.activeOverlayMode == required.activeOverlayMode &&
           candidate.activeVectorOverlayMode == required.activeVectorOverlayMode;
}

} // namespace derivean::application
