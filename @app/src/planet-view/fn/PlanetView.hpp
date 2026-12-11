#pragma once
#include "planet-view/schema/PlanetView.hpp"

namespace derivean::application {

struct PlanetSurfaceSessionState;

[[nodiscard]] PlanetView readPlanetView(const PlanetSurfaceSessionState& session);

void setPlanetLayer(PlanetSurfaceSessionState& session, engine::camera::OrbitalDiagnosticOverlayMode mode);
[[nodiscard]] const char* applyPlanetView(PlanetSurfaceSessionState& session, const PlanetView& view);

} // namespace derivean::application
