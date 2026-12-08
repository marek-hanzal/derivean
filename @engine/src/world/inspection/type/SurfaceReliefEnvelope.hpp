#pragma once

namespace derivean::engine::world {

// Planetary surface elevation bounds in metres relative to the reference sphere (#120).
struct SurfaceReliefEnvelope {
    double minSurfaceElevationMeters = -11256.0;
    double maxSurfaceElevationMeters = 11256.0;
};

} // namespace derivean::engine::world
