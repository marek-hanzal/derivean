#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/SampleTime.hpp"

#include <memory>

namespace derivean::engine::planetRun {

struct PlanetSample {
    std::shared_ptr<const simulation::planetColumns::PlanetColumns> columns;
    simulation::time::SampleTime time;
};

} // namespace derivean::engine::planetRun
