#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "camera/schema/VectorOverlayMode.hpp"

namespace derivean::render::world {

// Controls whether buildPlanetSurfaceMap eagerly computes every diagnostic layer and vector overlay or only the
// currently viewed overlay during active Deep-Time stepping. When fastOrbitalLivePlayback is true (and the active
// overlay does not require full climate/drainage process relief), heavy climate PDE solves and impact spatial indexing
// are deferred until Deep-Time pauses.
struct PlanetSurfaceMapBuildOptions {
    bool buildAllDiagnosticLayers = true;
    bool fastOrbitalLivePlayback = false;
    engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode =
        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    engine::camera::VectorOverlayMode activeVectorOverlayMode = engine::camera::VectorOverlayMode::None;
    bool showEdgeOverlay = false;

    bool operator==(const PlanetSurfaceMapBuildOptions&) const = default;
};

[[nodiscard]] constexpr bool overlayRequiresFullProcessRelief(
    engine::camera::OrbitalDiagnosticOverlayMode overlayMode,
    engine::camera::VectorOverlayMode /*vectorOverlayMode*/) noexcept {
    return overlayMode == engine::camera::OrbitalDiagnosticOverlayMode::Precipitation ||
           overlayMode == engine::camera::OrbitalDiagnosticOverlayMode::Aridity;
}

[[nodiscard]] constexpr bool buildOptionsRequireFullProcessRelief(
    const PlanetSurfaceMapBuildOptions& buildOptions) noexcept {
    return !buildOptions.fastOrbitalLivePlayback || buildOptions.buildAllDiagnosticLayers ||
           overlayRequiresFullProcessRelief(buildOptions.activeOverlayMode, buildOptions.activeVectorOverlayMode);
}

} // namespace derivean::render::world
