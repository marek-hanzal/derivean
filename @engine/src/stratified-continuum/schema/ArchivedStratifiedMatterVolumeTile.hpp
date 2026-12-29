#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTileKey.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratifiedContinuum {

// Compact persisted record for an evicted live-mutated StratifiedMatterVolumeTile stored in the bounded
// mutated-tile archive, preserving exact RLE spans, tile revision, and physical catch-up timestamp while
// releasing transient envelope metadata and excess vector capacity.
struct ArchivedStratifiedMatterVolumeTile {
    StratifiedMatterVolumeTileKey key{};
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 northAxisUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = 6'371'000.0;
    double halfExtentEastMeters = 64.0;
    double halfExtentNorthMeters = 64.0;
    double edgeBlendMarginMeters = 6.0;
    bool active = false;
    std::uint64_t tileRevision = 1U;
    double lastAdvancedPhysicalSeconds = 0.0;
    std::uint64_t lastAdvancedQuantumIndex = 0U;
    StratifiedContinuumMaterialCatalog catalog{};
    StratifiedMatterVolume volume{};
};

} // namespace derivean::engine::stratifiedContinuum
