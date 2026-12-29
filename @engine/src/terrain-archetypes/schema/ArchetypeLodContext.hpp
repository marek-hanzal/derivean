#pragma once

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Physical per-tile level-of-detail context passed from TerrainTileManager into the archetype hierarchy so every
// archetype deterministically self-gates its own Nyquist wavelength spectrum, near-field 3D overhang extrusion, and
// micro-clutter instance emission with zero hardcoded archetype branches in the renderer.
struct ArchetypeLodContext {
    std::uint32_t lodLevel = 0U;
    double tileEdgeMeters = 16.0;
    double distanceToObserverMeters = 0.0;
    double horizontalFilterWidthMeters = 0.25;
    double metersPerPixel = 0.05;

    [[nodiscard]] friend bool operator==(const ArchetypeLodContext&, const ArchetypeLodContext&) noexcept = default;
};

} // namespace derivean::engine::terrainArchetypes
