#pragma once

#include "terrain-archetypes/schema/ArchetypeMeshletContribution.hpp"
#include "terrain-archetypes/schema/ArchetypeSdfContribution.hpp"
#include "terrain-archetypes/schema/ArchetypeSurfelContribution.hpp"

namespace derivean::engine::terrainArchetypes {

// Declarative composite geometry output descriptor specifying any combination of SDF, sharp procedural GPU meshlets,
// and 3D micro-detail surfels writing into the shared Unified Depth + Visibility Buffer.
struct ArchetypeGeometryContributions {
    ArchetypeSdfContribution sdfContribution{};
    ArchetypeMeshletContribution meshletContribution{};
    ArchetypeSurfelContribution surfelContribution{};

    [[nodiscard]] constexpr bool hasAnyContribution() const noexcept {
        return sdfContribution.enabled || meshletContribution.enabled || surfelContribution.enabled;
    }

    [[nodiscard]] constexpr bool isHybridComposite() const noexcept {
        const int activeChannelCount = (sdfContribution.enabled ? 1 : 0) + (meshletContribution.enabled ? 1 : 0) +
                                       (surfelContribution.enabled ? 1 : 0);
        return activeChannelCount >= 2;
    }

    bool operator==(const ArchetypeGeometryContributions&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
