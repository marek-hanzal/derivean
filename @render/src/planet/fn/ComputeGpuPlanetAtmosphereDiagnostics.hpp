#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "threading/service/NativeThreadPool.hpp"

#include <span>

namespace derivean::render::simulation {

struct AtmosphereInitialEnergyBaseline {
    double initialTotalAtmosphereMassKilograms = 0.0;
    double initialTotalLowerAtmosphereThermalEnergyJoules = 0.0;
    double initialTotalUpperAtmosphereThermalEnergyJoules = 0.0;
    double initialTotalAtmosphereKineticEnergyJoules = 0.0;
    double initialTotalAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double lastAtmosphereDynamicsSubstepSeconds = 0.0;
    double observedPeakAtmosphereWaveSpeedMetersPerSecond = 0.0;
    double initialTotalAtmosphereTracerMassKilograms = 0.0;
    double initialTotalAtmosphereTracerEnthalpyJoules = 0.0;
};

// Reduces GPU 2-layer atmosphere state into PlanetDiagnostics and closes the full hydrostatic
// planetary energy budget (including surface geopotential energy) via @simulation (#383, #384).
void reduceGpuPlanetAtmosphereDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> gpuAtmosphereStates,
    const AtmosphereInitialEnergyBaseline& initialAtmosphereBaseline,
    double initialTotalSurfaceThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    engine::threading::NativeThreadPool* efficiencyThreadPool,
    derivean::simulation::planet::PlanetDiagnostics& diagnostics
) noexcept;

} // namespace derivean::render::simulation
