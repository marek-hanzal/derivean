#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

struct PreparedBolideTileCraterList;

// Column-hoisted 2D archetype parameters computed once per horizontal (east, south) column and reused across all
// vertical corner evaluations, analytical edge-crossing gradients, and vertex surface-matter attribution.
struct ArchetypeThreeDimensionalColumnCache {
    ArchetypeIdentifier primaryIdentifier = ArchetypeIdentifier::Fallback;
    bool initialized = false;
    bool hasActiveThreeDimensionalDetail = false;
    bool hasCachedMatterParameters = false;
    double primaryWeight = 0.0;
    double primaryNyquistWeight = 0.0;
    double secondaryNyquistWeight = 0.0;
    double baseElevationMeters = 0.0;
    double horizontalFilterWidthMeters = 0.25;
    double gateOne = 0.0;
    double gateTwo = 0.0;
    double gateThree = 0.0;
    double referenceElevationOneMeters = 0.0;
    double referenceElevationTwoMeters = 0.0;
    double scaleOne = 1.0;
    double maximumDeltaBoundMeters = 0.0;
    double surfaceWindowInnerMeters = 0.0;
    double surfaceWindowOuterMeters = 0.0;
    double matterFieldOne = 0.0;
    double matterFieldTwo = 0.0;
    double matterFieldThree = 0.5;
    double matterFieldFour = 0.0;
    double matterFieldFive = 0.0;
    double matterFieldSix = 0.0;
    core::Vector3Double unitDirection{0.0, 1.0, 0.0};
    std::uint64_t planetSeed = 0U;
    const PreparedBolideTileCraterList* preparedBolideCraters = nullptr;
};

// Lightweight single-point macro elevation sample for exact 19x19 Band A coarse-brick corners without 3-tap slopes.
struct ArchetypeLandCornerElevationSample {
    double solidBedElevationMeters = 0.0;
    float threeDimensionalDetailAmplitudeMeters = 0.0f;
    bool valid = false;
};

} // namespace derivean::engine::terrainArchetypes
