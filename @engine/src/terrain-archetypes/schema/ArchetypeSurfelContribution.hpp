#pragma once

namespace derivean::engine::terrainArchetypes {

// Declarative micro-detail 3D surfel geometry channel contribution for a terrain archetype.
struct ArchetypeSurfelContribution {
    bool enabled = false;
    float weight = 0.0f;
    float maximumSlopeGradient = 0.65f;

    bool operator==(const ArchetypeSurfelContribution&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
