#pragma once

#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeDetailBudget.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <vector>

namespace derivean::engine::terrainArchetypes {

// Layer 4 (Micro Clutter): emits deterministic 3D micro-clutter instance records scaled by ArchetypeDetailBudget
// (chilled crust blocks on molten oceans, shallow shoreline clasts/carbonate rubble on water shelves; zero on
// Fallback).
[[nodiscard]] std::vector<ArchetypeInstanceRecord> evaluateMicroClutterArchetype(
    const core::Vector3Double& tileOriginMeters, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, const ArchetypeVolumeSample& volumeSample,
    const ArchetypeDetailBudget& detailBudget = {}, const ArchetypeDebugSettings& debugSettings = {});

} // namespace derivean::engine::terrainArchetypes
