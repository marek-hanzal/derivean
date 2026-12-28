#pragma once

#include "planet-view/schema/StratigraphicBoreholeUnitReading.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::planetView {

// Full surface-to-Moho stratigraphic borehole profile sampled directly from authoritative PlanetColumns::stratigraphy.
struct ColumnStratigraphyBoreholeReading {
    std::uint32_t columnIndex = 0U;
    double totalThicknessMeters = 0.0;
    double totalMassPerAreaKilogramsPerSquareMeter = 0.0;
    double totalPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double totalThermalResistanceSquareMeterKelvinPerWatt = 0.0;
    std::vector<StratigraphicBoreholeUnitReading> unitsSurfaceToMoho;
};

} // namespace derivean::engine::planetView
