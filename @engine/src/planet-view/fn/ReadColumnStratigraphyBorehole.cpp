#include "planet-view/fn/ReadColumnStratigraphyBorehole.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::planetView {

ColumnStratigraphyBoreholeReading readColumnStratigraphyBorehole(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex) {
    ColumnStratigraphyBoreholeReading reading{};
    reading.columnIndex = columnIndex;

    const auto& stratigraphy = columns.stratigraphy;
    const std::size_t index = static_cast<std::size_t>(columnIndex);
    if (index >= stratigraphy.activeUnitCount.size() || stratigraphy.layers.empty()) {
        return reading;
    }
    const std::uint32_t activeCount = std::min(static_cast<std::uint32_t>(stratigraphy.activeUnitCount[index]),
                                               static_cast<std::uint32_t>(stratigraphy.layers.size()));
    if (activeCount == 0U) {
        return reading;
    }

    const double referenceTemperatureKelvin =
        index < columns.crustTemperatureKelvin.size() ? columns.crustTemperatureKelvin[index] : 300.0;
    reading.unitsSurfaceToMoho.reserve(activeCount);

    double currentDepthBelowSurfaceMeters = 0.0;
    for (std::uint32_t reverseOffset = 0U; reverseOffset < activeCount; ++reverseOffset) {
        const std::uint32_t unitIndexFromMoho = (activeCount - 1U) - reverseOffset;
        const auto unit =
            simulation::columnStratigraphy::readStratigraphicHorizonUnit(stratigraphy, index, unitIndexFromMoho);
        const auto properties =
            simulation::columnStratigraphy::evaluateHorizonPhysicalProperties(unit, referenceTemperatureKelvin);
        const double topDepth = currentDepthBelowSurfaceMeters;
        const double baseDepth = topDepth + properties.bulkThicknessMeters;
        currentDepthBelowSurfaceMeters = baseDepth;

        reading.totalThicknessMeters += properties.bulkThicknessMeters;
        reading.totalMassPerAreaKilogramsPerSquareMeter += properties.totalBulkMassPerAreaKilogramsPerSquareMeter;
        reading.totalPoreFluidMassPerAreaKilogramsPerSquareMeter +=
            std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
        reading.totalThermalResistanceSquareMeterKelvinPerWatt += properties.thermalResistanceSquareMeterKelvinPerWatt;

        reading.unitsSurfaceToMoho.push_back(StratigraphicBoreholeUnitReading{
            .horizonIndexFromMoho = unitIndexFromMoho,
            .topDepthBelowSurfaceMeters = topDepth,
            .baseDepthBelowSurfaceMeters = baseDepth,
            .bulkThicknessMeters = properties.bulkThicknessMeters,
            .compactedBulkDensityKilogramsPerCubicMeter = properties.compactedBulkDensityKilogramsPerCubicMeter,
            .thermalConductivityWattsPerMeterKelvin = properties.effectiveThermalConductivityWattsPerMeterKelvin,
            .thermalResistanceSquareMeterKelvinPerWatt = properties.thermalResistanceSquareMeterKelvinPerWatt,
            .totalSolidMassPerAreaKilogramsPerSquareMeter = properties.solidBulkMassPerAreaKilogramsPerSquareMeter,
            .poreFluidMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter),
            .porosityFraction = static_cast<double>(unit.porosityFraction),
            .poreFluidSaturationFraction = properties.poreFluidSaturationFraction,
            .cementationFraction = static_cast<double>(unit.cementationFraction),
            .brittleDamageFraction = static_cast<double>(unit.brittleDamageFraction),
            .basalUnconformitySharpness = static_cast<double>(unit.basalUnconformitySharpness),
            .depositionTimeGigayears = static_cast<double>(unit.depositionTimeGigayears),
            .causalHistoryEventIdentifier = unit.causalHistoryEventIdentifier,
            .dominantLithology = properties.dominantLithology,
        });
    }
    return reading;
}

} // namespace derivean::engine::planetView
