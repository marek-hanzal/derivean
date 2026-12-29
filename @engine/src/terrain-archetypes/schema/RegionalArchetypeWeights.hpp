#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/ArchetypeTileRevisionSignature.hpp"

#include <array>

namespace derivean::engine::terrainArchetypes {

// Regional layer (Layer 2): normalized multi-vector archetype weights and split structural/surficial tile signatures.
struct RegionalArchetypeWeights {
    ArchetypeIdentifier primaryIdentifier = ArchetypeIdentifier::Fallback;
    std::array<float, archetypeIdentifierCount> weights{1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    bool isFallback = true;
    ArchetypeTileRevisionSignature revisionSignature{};

    bool operator==(const RegionalArchetypeWeights&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
