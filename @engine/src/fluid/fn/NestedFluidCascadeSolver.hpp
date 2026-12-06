#pragma once

#include "fluid/service/FluidWorkerPool.hpp"
#include "fluid/type/NestedFluidCascade.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/VoxelColumnSample.hpp"

#include <cstdint>

namespace derivean::engine::fluid {

// Initializes the 12-ring nested conservative finite-volume magma wave cascade (0.125 m to 16.384 km)
// obeying Airy (1845) deep-fluid gravity wave dispersion and Berger & Oliger (1984) nested hierarchy.
NestedFluidCascade initializeNestedFluidCascade(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const voxel::SurfaceAnchor& surfaceAnchor
);

// Advances all 12 conservative finite-volume fluid rings in parallel across worker threads.
void advanceNestedFluidCascade(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    NestedFluidCascade& cascade,
    double requestedDeltaSeconds,
    FluidWorkerPool& workerPool
);

// Shifts every ring by exact integer column increments as the player walks or flies across the planet,
// keeping multi-scale waves anchored continuously in physical world space.
void shiftNestedFluidCascadeByLocalMeters(
    NestedFluidCascade& cascade,
    double deltaEastMeters,
    double deltaNorthMeters
) noexcept;

// Fast mesher-only evaluator reading only fluidDepthMeters and temperatureKelvin across active rings.
void evaluateCascadeHeightAndTemperatureAtLocalMeters(
    const NestedFluidCascade& cascade,
    double localEastMeters,
    double localNorthMeters,
    std::uint32_t minimumRingLevel,
    double& waveHeightOffsetOut,
    double& temperatureOffsetOut
) noexcept;

// Evaluates the C1-continuous wave height anomaly, temperature anomaly, and velocity summed across
// all active fluid rings covering (localEastMeters, localNorthMeters).
void evaluateCascadeWaveOffsetAtLocalMeters(
    const NestedFluidCascade& cascade,
    double localEastMeters,
    double localNorthMeters,
    std::uint32_t minimumRingLevel,
    double& waveHeightOffsetOut,
    double& temperatureOffsetOut,
    double& velocityEastOut,
    double& velocityNorthOut,
    double& depthRateOut,
    double& temperatureRateOut
) noexcept;

// Samples full authoritative physical state (including 0.125 m voxel + 1/16 vertical surface layer)
// at any local tangent offset from SurfaceAnchor out to the 262 km planetary horizon.
voxel::VoxelColumnSample samplePlanetSurfaceWithCascade(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    const NestedFluidCascade& cascade,
    double localEastMeters,
    double localNorthMeters
) noexcept;

} // namespace derivean::engine::fluid
