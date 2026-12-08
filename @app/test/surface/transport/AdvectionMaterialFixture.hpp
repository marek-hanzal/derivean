#pragma once

#include "material/type/MaterialIdentifier.hpp"

#include <initializer_list>

namespace derivean::render::device { class GraphicsDevice; }
namespace derivean::render::simulation { class GpuSimulationEngine; }
namespace derivean::simulation::planet { struct PlanetConfiguration; }

namespace derivean::application::test::surface::transport {

bool uploadAdvectionTestMaterialTable(
    const render::device::GraphicsDevice& graphicsDevice,
    const simulation::planet::PlanetConfiguration& configuration,
    const render::simulation::GpuSimulationEngine& simulationEngine,
    std::initializer_list<simulation::material::MaterialIdentifier> inviscidMaterials
);

} // namespace derivean::application::test::surface::transport
