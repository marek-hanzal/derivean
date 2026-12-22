#pragma once

#include "column-aeolian/schema/ColumnAeolianStepSummary.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAeolian {

// Advances dry planetary aeolian wind transport & eolian relief smoothing across solid subaerial Voronoi columns
// (Shao & Lu 2000; Kok et al. 2012; Golombek et al. 2006, 2014). Strictly conserves basalt, felsic, surface-iron mass
// and crustal internal energy with exact 1T == NT bitwise parity and exact zero-cost invariance in vacuum or on fully
// molten magma oceans.
[[nodiscard]] std::expected<ColumnAeolianStepSummary, std::string> evolveColumnAeolian(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnAeolian
