#pragma once

#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <vector>

namespace derivean::engine::terrainArchetypes {

// Layer 4 (Micro Clutter): self-gates deterministically from physical ArchetypeLodContext distance and screen-space
// footprint (emitting zero instances and zero allocations beyond its physical visibility threshold).
[[nodiscard]] std::vector<ArchetypeInstanceRecord> evaluateMicroClutterArchetype(
    const core::Vector3Double& tileOriginMeters, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, const ArchetypeVolumeSample& volumeSample,
    const ArchetypeLodContext& lodContext = {}, const ArchetypeDebugSettings& debugSettings = {});

} // namespace derivean::engine::terrainArchetypes
