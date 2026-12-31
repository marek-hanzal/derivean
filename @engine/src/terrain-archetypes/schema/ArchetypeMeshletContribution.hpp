#pragma once

#include "terrain-archetypes/schema/ProceduralMeshletMechanismKind.hpp"

namespace derivean::engine::terrainArchetypes {

// Declarative sharp procedural triangular meshlet geometry channel contribution for a terrain archetype.
struct ArchetypeMeshletContribution {
    bool enabled = false;
    ProceduralMeshletMechanismKind mechanismKind = ProceduralMeshletMechanismKind::None;
    float weight = 0.0f;
    float cellRadiusMeters = 0.0f;
    float jointHalfWidthMeters = 0.0f;
    float edgeBevelMeters = 0.0f;
    float fanTiltStrength = 0.0f;
    float transverseFractureSpacingMeters = 0.0f;
    float maximumActivationDistanceMeters = 128.0f;

    bool operator==(const ArchetypeMeshletContribution&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
