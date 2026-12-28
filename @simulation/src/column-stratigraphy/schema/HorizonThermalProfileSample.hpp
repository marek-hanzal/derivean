#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

// Layered conductive/magmatic geotherm and overburden pressure profile evaluated at the midpoint of each active
// horizon (index 0 = basal Moho, activeUnitCount - 1 = exposed surface).
struct HorizonThermalProfileSample {
    std::uint32_t activeUnitCount = 0U;
    std::array<double, maximumStratigraphicUnitsPerColumn> topTemperatureKelvin{};
    std::array<double, maximumStratigraphicUnitsPerColumn> midpointTemperatureKelvin{};
    std::array<double, maximumStratigraphicUnitsPerColumn> baseTemperatureKelvin{};
    std::array<double, maximumStratigraphicUnitsPerColumn> midpointPressurePascals{};
    std::array<double, maximumStratigraphicUnitsPerColumn> overburdenMassPerAreaKilogramsPerSquareMeter{};
    std::array<double, maximumStratigraphicUnitsPerColumn> bulkThicknessMeters{};
    std::array<double, maximumStratigraphicUnitsPerColumn> thermalResistanceSquareMeterKelvinPerWatt{};
    double totalThicknessMeters = 0.0;
    double totalThermalResistanceSquareMeterKelvinPerWatt = 0.0;
    double upperHalfThermalResistanceSquareMeterKelvinPerWatt = 0.0;
    double mohoTemperatureKelvin = 0.0;
};

} // namespace derivean::simulation::columnStratigraphy
