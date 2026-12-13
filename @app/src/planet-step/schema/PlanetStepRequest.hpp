#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet/schema/PlanetState.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::application {

struct PlanetStepRequest {
    simulation::planet::PlanetState confirmed;
    simulation::time::SimulationClock target;
    std::uint64_t worldRunIdentifier;
    std::uint64_t snapshotRevision;
    double volumeDepthMeters;
    std::shared_ptr<const engine::surfaceExplorer::SurfaceRelief> terrain;
    // Only the first target is reserved. The worker may also prepare subsequent
    // live pulses already due, in order, until the generation boundary.
    double intervalSeconds = 0.0;
    std::size_t tickCount = 1;
    engine::camera::OrbitalDiagnosticOverlayMode mapMode = engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
};

} // namespace derivean::application
