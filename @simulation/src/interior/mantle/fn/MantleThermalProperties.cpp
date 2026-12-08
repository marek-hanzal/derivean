#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"

#include <algorithm>

namespace derivean::simulation::interior {

double computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    return std::max(0.0, configuration.mantleReferenceDensityKilogramsPerCubicMeter) *
           std::max(0.0, configuration.mantleSpecificHeatCapacityJoulesPerKilogramKelvin) *
           std::max(0.0, configuration.mantleEffectiveThermalThicknessMeters);
}

bool isTwoLayerMantleConvectionActive(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    return configuration.enableInteriorGeothermalHeat &&
           configuration.enableMantleConvectionAndPlumes &&
           configuration.upperMantleHeatCapacityFraction > 0.0 &&
           configuration.upperMantleHeatCapacityFraction < 1.0;
}

double computeActiveUpperMantleHeatCapacityFraction(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    if (!isTwoLayerMantleConvectionActive(configuration)) {
        return 1.0;
    }
    return std::clamp(configuration.upperMantleHeatCapacityFraction, 0.01, 0.99);
}

double computeUpperMantleInitialReferenceTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    if (!isTwoLayerMantleConvectionActive(configuration)) {
        return std::max(
            configuration.initialMantlePotentialTemperatureKelvin,
            configuration.minimumMantleTemperatureKelvin
        );
    }
    return std::max(
        configuration.initialMantlePotentialTemperatureKelvin + configuration.upperMantleInitialTemperatureOffsetKelvin,
        configuration.minimumMantleTemperatureKelvin
    );
}

double computeLowerMantleInitialReferenceTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept {
    if (!isTwoLayerMantleConvectionActive(configuration)) {
        return std::max(
            configuration.initialMantlePotentialTemperatureKelvin,
            configuration.minimumMantleTemperatureKelvin
        );
    }
    const double upperFraction = computeActiveUpperMantleHeatCapacityFraction(configuration);
    const double lowerFraction = 1.0 - upperFraction;
    const double upperReference = computeUpperMantleInitialReferenceTemperatureKelvin(configuration);
    const double actualUpperOffset = upperReference - configuration.initialMantlePotentialTemperatureKelvin;
    return std::max(
        configuration.initialMantlePotentialTemperatureKelvin - (upperFraction / lowerFraction) * actualUpperOffset,
        configuration.minimumMantleTemperatureKelvin
    );
}

} // namespace derivean::simulation::interior
