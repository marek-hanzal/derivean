#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamic-graph/fn/PointThermodynamics.hpp"

namespace derivean::simulation::thermal {
struct ThermodynamicReading;
using ThermodynamicView = std::shared_ptr<const ThermodynamicReading>;

[[nodiscard]] std::expected<ThermodynamicView, std::string> readThermodynamics(
    const PointLaws& laws, const std::shared_ptr<const world::MaterialFields>& fields);

// Keep the view alive while using the result. A point index is local to one retained field identity.
[[nodiscard]] const thermodynamics::ThermodynamicState* stateAt(
    const ThermodynamicView& view, const std::shared_ptr<const world::MaterialFields>& fields, std::size_t point);
} // namespace derivean::simulation::thermal
