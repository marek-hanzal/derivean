#pragma once
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/service/RunController.hpp"

namespace derivean::engine::planetRun {
extern template class RunController<PlanetModel>;
using PlanetRun = RunController<PlanetModel>;
using Status = RunStatus<Snapshot>;
} // namespace derivean::engine::planetRun
