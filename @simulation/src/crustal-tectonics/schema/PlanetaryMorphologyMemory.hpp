#pragma once

#include "crustal-tectonics/schema/ColumnMorphologyState.hpp"
#include "crustal-tectonics/schema/EdgeMorphologyState.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalTectonics {

// Authoritative persistent tectonic and volcanic landform memory carried across deep-time steps and archives.
struct PlanetaryMorphologyMemory {
    std::uint64_t revision = 0U;
    std::vector<ColumnMorphologyState> columns;
    std::vector<EdgeMorphologyState> edges;

    bool operator==(const PlanetaryMorphologyMemory&) const = default;
};

} // namespace derivean::simulation::crustalTectonics
