#pragma once

#include "planet/schema/PlanetFrame.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <cstdint>
#include <string_view>

namespace derivean::application::ui {

// Evaluates the dominant regional terrain archetype directly beneath the 3D surface camera using the existing
// observer/UI archetype display labels. Only invoked when the performance overlay is visible in 3D surface mode.
[[nodiscard]] inline std::string_view resolveCameraDominantArchetypeLabel(
    const PlanetFrame& frame, std::uint32_t& delaunayTriangleHintInOut) noexcept {
    if (!frame.surface.active || frame.surface.mapOverlayOpen || !frame.status.snapshot) {
        return {};
    }
    const double planetRadiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;
    const auto explorerDirection =
        engine::surfaceExplorer::surfaceExplorerDirection(frame.surface.explorer, planetRadiusMeters);
    const core::Vector3Double unitDirection{explorerDirection.x, explorerDirection.y, explorerDirection.z};

    if (frame.surface.relief != nullptr) {
        const auto worldContext = engine::terrainArchetypes::sampleWorldArchetypeContextDirect(
            *frame.surface.relief, unitDirection, planetRadiusMeters, delaunayTriangleHintInOut);
        const auto regionalWeights = engine::terrainArchetypes::evaluateRegionalArchetype(worldContext, {}, false);
        return engine::terrainArchetypes::archetypeIdentifierDisplayLabel(regionalWeights.primaryIdentifier);
    }

    if (const auto* columns = frame.status.snapshot->columns();
        columns != nullptr && frame.status.snapshot->surfaceGrid() != nullptr) {
        const std::uint32_t columnIndex =
            world::voronoiSphere::locateVoronoiCell(*frame.status.snapshot->surfaceGrid(), unitDirection);
        const auto worldContext =
            engine::terrainArchetypes::buildWorldArchetypeContextFromPlanetColumn(*columns, columnIndex);
        const auto regionalWeights = engine::terrainArchetypes::evaluateRegionalArchetype(worldContext, {}, false);
        return engine::terrainArchetypes::archetypeIdentifierDisplayLabel(regionalWeights.primaryIdentifier);
    }
    return {};
}

} // namespace derivean::application::ui
