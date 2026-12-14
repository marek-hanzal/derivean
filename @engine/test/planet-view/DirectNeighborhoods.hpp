#pragma once
#include "planet-run/service/MaterialColumn.hpp"
#include "planet-view/schema/NeighborhoodReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test::planetChecks {
planetView::NeighborhoodReading directNeighborhood(const world::MatterView& matter,
                                                   const planetRun::MaterialColumn& material,
                                                   world::Vector3Double positionMeters, double halfWidthMeters);
}
