#pragma once

#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "threading/service/NativeThreadPool.hpp"

#include <span>

namespace derivean::render::simulation {

// Reduces authoritative GPU 2-layer atmospheric tracer state into PlanetDiagnostics and computes
// 48-bit relative mass and enthalpy closure drifts via the shared @simulation tracer contract (#385).
void reduceGpuPlanetAtmosphereTracerDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> gpuTracerStates,
    double initialTotalAtmosphereTracerMassKilograms,
    double initialTotalAtmosphereTracerEnthalpyJoules,
    engine::threading::NativeThreadPool* efficiencyThreadPool,
    derivean::simulation::planet::PlanetDiagnostics& diagnostics
) noexcept;

} // namespace derivean::render::simulation
