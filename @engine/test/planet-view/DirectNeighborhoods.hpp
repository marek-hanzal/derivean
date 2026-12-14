#pragma once
#include "planet-run/service/MaterialColumn.hpp"
#include "planet-view/schema/NeighborhoodReading.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <string_view>

namespace derivean::engine::test::planetChecks {
planetView::NeighborhoodReading directNeighborhood(const world::MatterView& matter,
                                                   const planetRun::MaterialColumn& material,
                                                   world::Vector3Double positionMeters, double halfWidthMeters);
void compareValue(double actual, double expected, std::string_view quantity, double relativeTolerance);
void compareNeighborhood(const planetView::NeighborhoodReading& actual, const planetView::NeighborhoodReading& expected,
                         double relativeTolerance = 1e-10);
} // namespace derivean::engine::test::planetChecks
