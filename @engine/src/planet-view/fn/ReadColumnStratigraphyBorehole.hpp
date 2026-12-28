#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-view/schema/ColumnStratigraphyBoreholeReading.hpp"

#include <cstdint>

namespace derivean::engine::planetView {

// Reads the authoritative stratigraphic horizon stack of columnIndex ordered from the exposed surface downward to the
// basal Moho (unit 0) without mutating simulation state.
[[nodiscard]] ColumnStratigraphyBoreholeReading readColumnStratigraphyBorehole(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex);

} // namespace derivean::engine::planetView
