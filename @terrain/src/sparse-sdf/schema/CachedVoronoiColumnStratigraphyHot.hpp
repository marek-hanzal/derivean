#pragma once

#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"

namespace derivean::terrain::sparseSdf {

// Hot per-Voronoi-column cached stratigraphic horizon profile read by parallel worker threads during clipmap cell
// evaluation without striding across cold 528-byte packed GPU stratigraphy records.
struct CachedVoronoiColumnStratigraphyHot {
    engine::terrainArchetypes::SharedColumnHorizonProfile horizons{};
    bool valid = false;
};

} // namespace derivean::terrain::sparseSdf
