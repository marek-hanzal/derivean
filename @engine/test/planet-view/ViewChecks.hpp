#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/View.hpp"

namespace derivean::engine::test::planetChecks {
void checkViewControls();
void checkNeighborhoods();
void checkMotionReadings();
void checkPlanetView(const planetRun::Snapshot& snapshot, planetView::View& view);
} // namespace derivean::engine::test::planetChecks
