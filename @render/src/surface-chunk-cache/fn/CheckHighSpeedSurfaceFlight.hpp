#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cmath>

namespace derivean::render::world {

inline constexpr double highSpeedSurfaceFlightThresholdMetersPerSecond = 150.0;

[[nodiscard]] inline bool isHighSpeedSurfaceFlight(const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    return explorer.flying && std::hypot(explorer.lastObservedFlightVelocityMetersPerSecond.x,
                                         explorer.lastObservedFlightVelocityMetersPerSecond.y) >
                                  highSpeedSurfaceFlightThresholdMetersPerSecond;
}

[[nodiscard]] inline bool canUseHighSpeedFineHeightfield(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary) noexcept {
    if (!isHighSpeedSurfaceFlight(explorer) || planetary == nullptr || planetary->hasSurfaceGaps) {
        return false;
    }
    if (relief == nullptr) {
        return true;
    }
    const bool hasActiveLocalFlow = relief->localFlow != nullptr &&
                                    engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) &&
                                    !relief->localFlow->ambientOnly;
    const bool hasActiveLiveBolideCraters =
        relief->liveBolideCraters != nullptr &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get());
    const bool hasActiveLiveSeismicEdits =
        relief->liveSeismicEdits != nullptr &&
        engine::seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get());
    return !hasActiveLocalFlow && !hasActiveLiveBolideCraters && !hasActiveLiveSeismicEdits;
}

} // namespace derivean::render::world
