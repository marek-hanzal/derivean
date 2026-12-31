#pragma once

namespace derivean::engine::terrainArchetypes {

// Declarative signed-distance field geometry channel contribution for a terrain archetype.
struct ArchetypeSdfContribution {
    bool enabled = false;
    float weight = 0.0f;
    bool carriesUnderlyingSubstrate = true;
    bool delegatesSharpSurfaceToMeshlets = false;

    bool operator==(const ArchetypeSdfContribution&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
