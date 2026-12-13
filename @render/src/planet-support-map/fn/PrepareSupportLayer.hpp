#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "silicate-strength/schema/SilicateStrength.hpp"

namespace derivean::render::world {

// Derived fields belong to one immutable inventory. Prepare only the requested overlay.
[[nodiscard]] bool prepareSupportLayer(PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mode);

[[nodiscard]] std::optional<simulation::planet::SilicateStrength> readMapStrength(const PlanetSurfaceMap& map,
                                                                                  std::size_t cell);
[[nodiscard]] std::optional<double> readShearStrengthPascals(const PlanetSurfaceMap& map, std::size_t cell);
[[nodiscard]] std::optional<double> readShellThicknessMeters(const PlanetSurfaceMap& map, std::size_t cell);

} // namespace derivean::render::world
