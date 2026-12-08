#pragma once

namespace derivean::render::device { class GraphicsDevice; }
namespace derivean::render::simulation { class GpuSimulationEngine; }
namespace derivean::engine::world { struct SimulationWorldState; }

namespace derivean::application::test::interior {

constexpr double interiorJulianYearSeconds = 365.25 * 86400.0;

double computeSurfaceNormalizedBudgetResidual(const engine::world::SimulationWorldState& world) noexcept;
void advancePlanetOnlyWarpYears(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& engine,
    engine::world::SimulationWorldState& world,
    double deltaYears
);

} // namespace derivean::application::test::interior
