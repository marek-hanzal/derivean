#pragma once
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include <memory>

namespace derivean::engine::test {
[[nodiscard]] simulation::hydrostatic::HydrostaticGeometry productionControlGeometry(unsigned surfaceRefinements = 0);
[[nodiscard]] planetRun::Status captureWithFields(planetRun::Status status,
                                                  std::shared_ptr<const world::MaterialFields> fields);
} // namespace derivean::engine::test
