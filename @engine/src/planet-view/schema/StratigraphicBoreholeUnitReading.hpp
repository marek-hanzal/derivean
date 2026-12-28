#pragma once

#include "column-stratigraphy/schema/HorizonPhysicalProperties.hpp"

#include <cstdint>

namespace derivean::engine::planetView {

// Read-only borehole horizon reading for one stratigraphic unit inside a Voronoi column, ordered from the exposed
// planetary surface downward toward the basal Moho.
struct StratigraphicBoreholeUnitReading {
    std::uint32_t horizonIndexFromMoho = 0U;
    double topDepthBelowSurfaceMeters = 0.0;
    double baseDepthBelowSurfaceMeters = 0.0;
    double bulkThicknessMeters = 0.0;
    double compactedBulkDensityKilogramsPerCubicMeter = 0.0;
    double thermalConductivityWattsPerMeterKelvin = 0.0;
    double thermalResistanceSquareMeterKelvinPerWatt = 0.0;
    double totalSolidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double poreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double porosityFraction = 0.0;
    double poreFluidSaturationFraction = 0.0;
    double cementationFraction = 0.0;
    double brittleDamageFraction = 0.0;
    double basalUnconformitySharpness = 0.0;
    double depositionTimeGigayears = 0.0;
    std::uint64_t causalHistoryEventIdentifier = 0U;
    simulation::columnStratigraphy::HorizonDominantLithology dominantLithology =
        simulation::columnStratigraphy::HorizonDominantLithology::Empty;
};

} // namespace derivean::engine::planetView
