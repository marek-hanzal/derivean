#pragma once

#include "column-stratigraphy/schema/HorizonDominantLithology.hpp"

namespace derivean::simulation::columnStratigraphy {

// Derived physical geometry, compacted density, pore capacity, saturation, and thermal resistance of one horizon unit.
struct HorizonPhysicalProperties {
    double solidGrainVolumePerAreaMeters = 0.0;
    double bulkThicknessMeters = 0.0;
    double solidBulkMassPerAreaKilogramsPerSquareMeter = 0.0;
    double totalBulkMassPerAreaKilogramsPerSquareMeter = 0.0;
    double compactedBulkDensityKilogramsPerCubicMeter = 0.0;
    double poreFluidCapacityPerAreaKilogramsPerSquareMeter = 0.0;
    double poreFluidSaturationFraction = 0.0;
    double effectiveThermalConductivityWattsPerMeterKelvin = 0.0;
    double thermalResistanceSquareMeterKelvinPerWatt = 0.0;
    HorizonDominantLithology dominantLithology = HorizonDominantLithology::Empty;
};

} // namespace derivean::simulation::columnStratigraphy
