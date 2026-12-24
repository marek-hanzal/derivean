#pragma once

#include "surface-relief/schema/SurfaceFlowFluidKind.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceExplorer {

// Immutable snapshot of the active local 3D surface-flow patch anchored in world-space sphere coordinates.
// Sampled identically by voxel chunk geometry, Jolt player collision, and surface support queries.
struct LocalSurfaceFlowSnapshot {
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 southAxisUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = 6.371e6;
    double minimumNormalDot = 0.999999;
    std::uint32_t gridSideCells = 0U;
    double cellSpacingMeters = 2.0;
    double halfExtentMeters = 0.0;
    double edgeBlendMarginMeters = 24.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double peakWaveHeightMeters = 0.0;
    double peakSolidifiedThicknessMeters = 0.0;
    double totalSolidifiedVolumeCubicMeters = 0.0;
    double ambientSkinReferenceBulkKelvin = 0.0;
    double ambientSkinReferenceInitialKelvin = 0.0;
    double ambientSkinTemperatureKelvin = 0.0;
    double ambientSkinSolidusKelvin = 0.0;
    double ambientSkinLiquidusKelvin = 0.0;
    double ambientSkinPercolationThreshold = 0.40;
    double sessionElapsedSeconds = 0.0;
    std::uint64_t worldCrustSeed = 0U;
    std::uint64_t patchRevision = 0U;
    SurfaceFlowFluidKind fluidKind = SurfaceFlowFluidKind::Magma;
    bool hasActiveMobileFlow = false;
    bool ambientOnly = false;
    bool useUniformAmbientShaderCooling = false;
    bool carriesObstacleAwareWaves = false;
    bool initializedWithAmbientOceanWaves = false;

    // Flat row-major (gridSideCells * gridSideCells) authoritative fluid/crust fields.
    std::vector<double> surfaceElevationMeters;
    std::vector<float> temperatureKelvin;
    std::vector<float> bulkTemperatureKelvin;
    std::vector<float> liquidMassFraction;
    std::vector<float> mobileDepthMeters;
    std::vector<float> accretedBedThicknessMeters;
    std::vector<glm::vec3> matteAlbedoRgb;
    // Per-cell flag (1 = initialized as equilibrium liquid ocean water, 0 = dry land) so dynamically drained
    // seabed (tsunami trough, tidal ebb, splash cavity) never snaps back to static sea level.
    std::vector<std::uint8_t> initialWaterMask;
    // Per-cell open-ocean wave exposure fraction in [0, 1]: 0.0 on dry rock and enclosed rock pools disconnected
    // from the open ocean perimeter, smoothly attenuated in leeward rock-barrier shadows, and 1.0 on open ocean.
    std::vector<float> waveExposureFraction;
    // Per-cell breaking surf and hydraulic bore foam fraction in [0, 1] computed from authoritative shallow-water
    // dynamics (steepness, flux convergence, swash Froude bore, upwind advection, and exponential bubble decay).
    // Strictly 0.0 on dry rock and calm enclosed pools.
    std::vector<float> breakingFoamFraction;
    // Per-cell Arakawa C-grid reconstructed horizontal water velocity in snapshot (eastAxisUnit, southAxisUnit) [m/s].
    // Exact 0.0 on dry cells; Kurganov-Petrova (2007) regularized for thin films below 0.02 m. Empty for magma.
    std::vector<float> surfaceVelocityEastMetersPerSecond;
    std::vector<float> surfaceVelocitySouthMetersPerSecond;
};

} // namespace derivean::engine::surfaceExplorer
