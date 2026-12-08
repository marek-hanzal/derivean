#pragma once

#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetAtmosphereTracerCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "planet/fn/ComputeGpuPlanetAtmosphereDiagnostics.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "threading/service/NativeThreadPool.hpp"
#include "time/type/SimulationClock.hpp"

#include <cstdint>
#include <span>

namespace derivean::render::simulation {

// Parallel E-core reduction computing global conservation metrics from a live GPU SCVT planet snapshot.
derivean::simulation::planet::PlanetDiagnostics computeGpuPlanetDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> gpuMantleLayerStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> gpuAtmosphereStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState> gpuAtmosphereTracerStates,
    double initialTotalMassKilograms,
    double initialTotalThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    const AtmosphereInitialEnergyBaseline& initialAtmosphereBaseline,
    const derivean::simulation::time::SimulationClock& elapsedSimulationClock,
    std::uint64_t completedStepCount,
    double lastStepDeltaSeconds,
    engine::threading::NativeThreadPool* efficiencyThreadPool
) noexcept;

derivean::simulation::planet::PlanetDiagnostics computeGpuPlanetDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> gpuMantleLayerStates,
    std::span<const engine::gpu::GpuPlanetAtmosphereCellState> gpuAtmosphereStates,
    double initialTotalMassKilograms,
    double initialTotalThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    const AtmosphereInitialEnergyBaseline& initialAtmosphereBaseline,
    const derivean::simulation::time::SimulationClock& elapsedSimulationClock,
    std::uint64_t completedStepCount,
    double lastStepDeltaSeconds,
    engine::threading::NativeThreadPool* efficiencyThreadPool
) noexcept;

derivean::simulation::planet::PlanetDiagnostics computeGpuPlanetDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> gpuMantleLayerStates,
    double initialTotalMassKilograms,
    double initialTotalThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    const derivean::simulation::time::SimulationClock& elapsedSimulationClock,
    std::uint64_t completedStepCount,
    double lastStepDeltaSeconds,
    engine::threading::NativeThreadPool* efficiencyThreadPool
) noexcept;

derivean::simulation::planet::PlanetDiagnostics computeGpuPlanetDiagnostics(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::span<const engine::gpu::GpuPlanetCellState> gpuCellStates,
    std::span<const engine::gpu::GpuPlanetMantleLayerState> gpuMantleLayerStates,
    double initialTotalMassKilograms,
    double initialTotalThermalEnergyJoules,
    double initialTotalMantleEnergyJoules,
    double elapsedTimeSeconds,
    std::uint64_t completedStepCount,
    double lastStepDeltaSeconds,
    engine::threading::NativeThreadPool* efficiencyThreadPool
) noexcept;

} // namespace derivean::render::simulation
