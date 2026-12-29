#pragma once

#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/LiveArchetypeEvents.hpp"
#include "terrain-archetypes/schema/MicroClutterTileBounds.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <vector>

namespace derivean::engine::terrainArchetypes {

// Layer 4 (Micro Clutter): deterministic planet-fixed 3D hash-grid emitter combining DetachedClastField (categories
// 1U..5U, 90..150 m fade) and GroundVegetationClutter (category 6U, 50..80 m fade), strictly self-gated via
// ArchetypeLodContext with zero allocations past visibility cutoffs.
[[nodiscard]] std::vector<ArchetypeInstanceRecord> evaluateMicroClutterArchetype(
    const core::Vector3Double& tileOriginMeters, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, const ArchetypeVolumeSample& volumeSample,
    const ArchetypeLodContext& lodContext = {}, const ArchetypeDebugSettings& debugSettings = {});

// Deterministic spatial-grid tile scatter over a half-open [westMeters, westMeters + edgeMeters) x
// [northMeters, northMeters + edgeMeters) tile footprint backed by authoritative SurfaceRelief, seating every clast,
// river boulder, and ground-vegetation tuft on the exact sculpted terrain height and local normal.
[[nodiscard]] std::vector<ArchetypeInstanceRecord> evaluateMicroClutterTileInstances(
    const MicroClutterTileBounds& tileBounds, const surfaceExplorer::SurfaceRelief& relief,
    const ArchetypeLodContext& lodContext = {}, const LiveArchetypeEvents& liveEvents = {},
    const ArchetypeDebugSettings& debugSettings = {});

// Deterministic spatial-grid tile scatter evaluated directly over a uniform/synthetic WorldArchetypeContext.
[[nodiscard]] std::vector<ArchetypeInstanceRecord> evaluateMicroClutterTileInstances(
    const MicroClutterTileBounds& tileBounds, const WorldArchetypeContext& referenceContext,
    const ArchetypeLodContext& lodContext = {}, const LiveArchetypeEvents& liveEvents = {},
    const ArchetypeDebugSettings& debugSettings = {});

} // namespace derivean::engine::terrainArchetypes
