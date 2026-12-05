#pragma once

#include "core/service/Workers.hpp"
#include "game/type/Frame.hpp"
#include "geometry/fn/TangentAnchor.hpp"
#include "planet/type/World.hpp"

namespace derivean {

// Projects the live S² spectral atmosphere around `anchor` into a 3-band WMO CloudField snapshot
// (32x32 tangent grid spanning 384 km) with real lifting condensation levels, lapse-rate ice share,
// Ekman-veered winds, snowlines, and dust/humidity haze for volumetric cloud rendering and shadows.
// Thread-safe overload taking immutable planet & air snapshots for off-thread background projection.
CloudProjection projectSphereClouds(
    const planet::Planet& planet,
    const weather::SpectralAir& air,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double calendarSeconds,
    core::Workers* pool,
    std::span<const seismology::GeoEvent> events,
    const volcanism::VolcanicFlowState* flowState = nullptr);

CloudProjection projectSphereClouds(
    const planet::World& sphere,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double calendarSeconds,
    core::Workers* pool = nullptr);

} // namespace derivean
