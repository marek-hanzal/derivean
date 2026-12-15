#pragma once

#include "tectonic-relief/schema/TectonicColumnDescriptor.hpp"
#include "tectonic-relief/schema/TectonicEdgeDescriptor.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::engine::tectonicRelief {

// Immutable per-snapshot edge-aligned tectonic and volume-conserving volcanic relief cache.
struct PlanetaryTectonicRelief {
    double planetRadiusMeters = 0.0;
    std::uint64_t sourceTectonicRevision = 0U;
    std::uint64_t sourceMorphologyRevision = 0U;
    std::vector<TectonicColumnDescriptor> columns;
    std::vector<TectonicEdgeDescriptor> edges;
    std::vector<std::array<std::uint32_t, 3>> triangleEdgeIndices;
    std::vector<std::uint8_t> triangleHasActiveEdges;
    double maximumUpliftMeters = 0.0;
    double maximumDepressionMeters = 0.0;
    bool hasActiveRelief = false;
    bool hasThrustOverhangs = false;
    bool hasVolcanoes = false;
    bool hasHotVolcanicVents = false;
};

} // namespace derivean::engine::tectonicRelief
