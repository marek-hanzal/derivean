#pragma once

#include "tectonic-relief/schema/TectonicColumnDescriptor.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::tectonicRelief {

// Immutable per-snapshot multi-scale tectonic, volcanic, and solidified basaltic relief state.
struct PlanetaryTectonicRelief {
    double planetRadiusMeters = 0.0;
    std::uint64_t detailSeed = 0U;
    std::uint64_t sourceTectonicRevision = 0U;
    std::vector<TectonicColumnDescriptor> columns;
    double maximumUpliftMeters = 0.0;
    double maximumDepressionMeters = 0.0;
    bool hasActiveRelief = false;
    bool hasThrustOverhangs = false;
    bool hasActiveVolcanoes = false;
};

} // namespace derivean::engine::tectonicRelief
