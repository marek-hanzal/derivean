#pragma once

#include "column-biosphere/schema/ColumnBiosphereStepResult.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnBiosphere {

// Evolves global O2-C_org-O3 biogeochemistry (marine oxygenic carbon burial, volcanic and crustal Fe2+ reductant
// titration, emergent Great Oxidation Event, oxidative kerogen weathering, and subduction redox closure) with exact
// elemental carbon, elemental oxygen, total mass, and sensible enthalpy conservation. Strictly a no-op when
// !columns.parameters.enableBiosphere || !columns.parameters.enableAtmosphere.
[[nodiscard]] std::expected<ColumnBiosphereStepSummary, std::string> evolveColumnBiosphere(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, const BiosphereStepForcing& forcing,
    std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnBiosphere
