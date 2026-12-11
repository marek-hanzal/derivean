#pragma once
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "planet-view/schema/PlanetView.hpp"

namespace derivean::application {

struct PlanetSurfaceSessionState;

[[nodiscard]] inline PlanetView readPlanetView(const SurfaceNavigation& navigation, bool hudVisible) {
    return {navigation.opened,
            navigation.camera.orbitalFlatMapEnabled,
            navigation.mapMode,
            navigation.showRegionGrid,
            navigation.showVectorOverlay,
            navigation.showEdgeOverlay,
            hudVisible};
}

void setPlanetLayer(PlanetSurfaceSessionState& session, engine::camera::OrbitalDiagnosticOverlayMode mode);
[[nodiscard]] const char* applyPlanetView(PlanetSurfaceSessionState& session, const PlanetView& view);

} // namespace derivean::application
