#pragma once
#include "sample-time/schema/SampleTime.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test::spatialAccuracy {
void checkLegacyExecution(const world::MatterView& uniform, const world::MatterView& motion,
                          const simulation::time::SampleTime& time);
} // namespace derivean::engine::test::spatialAccuracy
