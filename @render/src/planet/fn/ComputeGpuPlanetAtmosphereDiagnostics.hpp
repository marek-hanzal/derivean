#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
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
    double lastAtmosphereDynamicsSubstepSeconds = 0.0;
};

// Reduces GPU 2-layer atmosphere state into PlanetDiagnostics and closes the 7-term planetary energy
// budget using the single shared @simulation closure contract (#383).
void reduceGpuPlanetAtmosphereDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> gpuAtmosphereStates,
    const AtmosphereInitialEnergyBaseline& initialAtmosphereBaseline,
    double initialTotalSurfaceThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    engine::threading::NativeThreadPool* efficiencyThreadPool,
    derivean::simulation::planet::PlanetDiagnostics& diagnostics
) noexcept;

} // namespace derivean::render::simulation
