#include "thermal-sphere/fn/BuildSphericalThermalReservoir.hpp"

#include <numbers>

namespace derivean::simulation::thermalSphere {

SphericalThermalReservoir buildSphericalThermalReservoir(const ThermalSphereProperties& properties) noexcept {
    const double areaSquareMeters = 4.0 * std::numbers::pi * properties.radiusMeters * properties.radiusMeters;
    const double volumeCubicMeters = areaSquareMeters * properties.radiusMeters / 3.0;
    const double massKilograms = properties.densityKilogramsPerCubicMeter * volumeCubicMeters;
    const double heatCapacityJoulesPerSquareMeterKelvin =
        massKilograms * properties.specificHeatCapacityJoulesPerKilogramKelvin / areaSquareMeters;
    return {
        .massKilograms = massKilograms,
        .radiatingAreaSquareMeters = areaSquareMeters,
        .surfaceEnergyBudget = {
            .initialEnergyJoulesPerSquareMeter = heatCapacityJoulesPerSquareMeterKelvin * properties.initialTemperatureKelvin,
            .heatCapacityJoulesPerSquareMeterKelvin = heatCapacityJoulesPerSquareMeterKelvin,
            .emissivity = properties.emissivity,
        },
    };
}

} // namespace derivean::simulation::thermalSphere
