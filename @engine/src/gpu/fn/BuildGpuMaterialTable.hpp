#pragma once

#include "gpu/type/GpuMaterialParameters.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include <vector>

namespace derivean::engine::gpu {

// Builds the 128-entry GPU material parameters table ([0..63] native phase, [64..127] molten phase)
// projected directly from @simulation MaterialCatalog using the authoritative PlanetConfiguration
// temperature bounds (zero hardcoded materials or temperature caps in GPU shaders, #78).
std::vector<GpuMaterialParameters> buildGpuMaterialParametersTable(
    const simulation::planet::PlanetConfiguration& planetConfiguration
);

} // namespace derivean::engine::gpu
