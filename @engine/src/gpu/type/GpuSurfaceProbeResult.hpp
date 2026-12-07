#pragma once

namespace derivean::engine::gpu {

// 96-byte (6 x float4) GPU compute probe readback struct for crosshair inspection and 5-point capsule locomotion (#110).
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

    float bedrockElevationMeters = 0.0f;
    float gpuMaterialIndex = 83.0f;
    float solidFraction = 0.0f;
    float poreMoistureFraction = 0.0f;

    // 4 cardinal capsule-perimeter ground heights at +/- 0.32 m around player feet for cliff collision & step-up (#110).
    float footEastSurfaceHeightMeters = 0.0f;
    float footWestSurfaceHeightMeters = 0.0f;
    float footNorthSurfaceHeightMeters = 0.0f;
    float footSouthSurfaceHeightMeters = 0.0f;

    // Live surface physics at player feet (solidFraction, flowEast, flowNorth, materialIndex) for buoyancy & drift (#110).
    float footSolidFraction = 1.0f;
    float footFlowVelocityEastMetersPerSecond = 0.0f;
    float footFlowVelocityNorthMetersPerSecond = 0.0f;
    float footGpuMaterialIndex = 83.0f;
};

} // namespace derivean::engine::gpu
