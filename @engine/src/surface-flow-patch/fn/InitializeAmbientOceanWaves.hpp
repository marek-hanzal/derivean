#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

#include <cstddef>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Seeds a newly built Water tile at t = 0 with conservative, exposure-masked ambient ocean waves and matched C-grid
// wave discharges so live ocean tiles start with physically propagating swells while preserving total tile water
// volume to < 1e-12 m^3 and leaving dry land, enclosed lagoons, and leeward rock shadows undisturbed.
void initializePatchAmbientOceanWaves(LocalSurfaceFlowPatch& patch);

// Combines a base planetary seam discharge with matching t = 0 ambient ocean wave discharge across a wet coupled seam.
[[nodiscard]] double combineCoupledSeamAmbientWaveDischarge(const LocalSurfaceFlowPatch& firstTile,
                                                            const LocalSurfaceFlowPatch& secondTile,
                                                            std::size_t firstIndex, std::size_t secondIndex,
                                                            glm::dvec3 edgeTangentUnit,
                                                            double baseSeamDischargeSquareMetersPerSecond) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
