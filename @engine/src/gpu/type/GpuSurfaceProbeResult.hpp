#pragma once

namespace derivean::engine::gpu {

// 64-byte (4 x float4) GPU compute probe readback struct for crosshair inspection and Walk-mode eye height.
struct GpuSurfaceProbeResult {
    float hitFoundFlag = 0.0f;
    float hitEastMeters = 0.0f;
    float hitNorthMeters = 0.0f;
    float hitSurfaceHeightMeters = 0.0f;

    float fluidDepthMeters = 0.0f;
    float temperatureKelvin = 2250.0f;
    float velocityEastMetersPerSecond = 0.0f;
    float velocityNorthMetersPerSecond = 0.0f;

    float depthRateMetersPerSecond = 0.0f;
    float temperatureRateKelvinPerSecond = 0.0f;
    float playerFootSurfaceHeightMeters = 0.0f;
    float hitDomainIndex = 0.0f;

    float minimumDepthMeters = 0.0f;
    float maximumDepthMeters = 0.0f;
    float minimumTemperatureKelvin = 0.0f;
    float maximumTemperatureKelvin = 0.0f;
};

} // namespace derivean::engine::gpu
