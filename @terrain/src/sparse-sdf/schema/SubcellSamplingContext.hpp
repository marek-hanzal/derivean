#pragma once

#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

namespace derivean::terrain::sparseSdf {

// Cached corner world/regional/multiscale context passed from sampleColumnContextClipmapCell into mid-range 2x2
// sub-cell elevation evaluation so half-cell offsets (5..10 m) avoid re-evaluating km-scale Voronoi and multiscale
// fields while computing exact local high-frequency relief residuals.
struct SubcellSamplingContext {
    engine::terrainArchetypes::WorldArchetypeContext worldContext{};
    engine::terrainArchetypes::RegionalArchetypeWeights regionalWeights{};
    engine::multiscaleField::MultiscaleFieldContext multiscaleContext{};
    double baseOffsetMeters = 0.0;
    float cornerReliefMeters = 0.0f;
    bool valid = false;
};

} // namespace derivean::terrain::sparseSdf
