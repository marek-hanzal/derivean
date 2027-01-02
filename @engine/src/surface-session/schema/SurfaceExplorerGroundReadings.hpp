#pragma once

namespace derivean::engine::surfaceSession {

// Authoritative physical ground readings directly beneath the 3D surface explorer.
struct SurfaceExplorerGroundReadings {
    double groundElevationMeters = 0.0;
    double surfaceSkinTemperatureKelvin = 0.0;
    double surfaceIronMassFraction = 0.0;
    bool hasSurfaceIronMassFraction = false;
    double surfaceLiquidMassFraction = 0.0;
    double surfaceWaterDepthMeters = 0.0;
    double surfaceSeaIceFraction = 0.0;
};

} // namespace derivean::engine::surfaceSession
