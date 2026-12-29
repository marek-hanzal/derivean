#pragma once

#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

namespace derivean::engine::terrainArchetypes {

// Applies orthogonal dynamic live surficial state (deposited material, rainfall/pore wetness darkening and roughness
// shift, and 3D snow/ice mantle cap with slope repose shedding) onto an evaluated VolumeChannel sample.
void applyLiveSurficialArchetypeModifiers(const WorldArchetypeContext& worldContext,
                                          const RegionalArchetypeWeights& regionalWeights,
                                          const ArchetypeFluidSample& fluidSample,
                                          ArchetypeVolumeSample& volumeInOut) noexcept;

} // namespace derivean::engine::terrainArchetypes
