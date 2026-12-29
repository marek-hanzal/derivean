#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTileKey.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratifiedContinuum {

// Planet-anchored mutable 3D Multi-Span RLE tile compiled from mesoscale stratigraphy or registered for live
// continuum evolution, paired with its exact tangent frame, perimeter blend margin, and vertical elevation envelope.
struct StratifiedMatterVolumeTile {
    StratifiedMatterVolumeTileKey key{};
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 northAxisUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = 6'371'000.0;
    double halfExtentEastMeters = 64.0;
    double halfExtentNorthMeters = 64.0;
    double edgeBlendMarginMeters = 6.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    bool hasMultiSpanAirGaps = false;
    bool active = false;
    bool hasLiveMutation = false;
    std::uint64_t tileRevision = 1U;
    double lastAdvancedPhysicalSeconds = 0.0;
    std::uint64_t lastAdvancedQuantumIndex = 0U;
    StratifiedContinuumMaterialCatalog catalog{};
    StratifiedMatterVolume volume{};
};

} // namespace derivean::engine::stratifiedContinuum
