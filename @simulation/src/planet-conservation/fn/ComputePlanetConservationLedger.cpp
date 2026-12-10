#include "planet-conservation/fn/ComputePlanetConservationLedger.hpp"

#include "planet-conservation/constant/PlanetConservationLimits.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::simulation::planetConservation {

PlanetConservationLedger computePlanetConservationLedger(const postImpact::PostImpactPlanetCooling& cooling,
                                                         const sphere::VoronoiSphereGrid& sphereGrid) noexcept {
    PlanetConservationLedger ledger{};
    ledger.radiatedEnergyJoules = cooling.radiatedEnergyJoules;
    ledger.absorbedSolarEnergyJoules = cooling.absorbedEnergyJoules;
    ledger.storedEnergyLossJoules = cooling.storedEnergyLossJoules;
    ledger.energyBalanceResidualJoules =
        cooling.storedEnergyLossJoules + cooling.absorbedEnergyJoules - cooling.radiatedEnergyJoules;

    const bool energyInputsFinite =
        std::isfinite(cooling.radiatedEnergyJoules) && std::isfinite(cooling.absorbedEnergyJoules) &&
        std::isfinite(cooling.storedEnergyLossJoules) && std::isfinite(ledger.energyBalanceResidualJoules);
    if (!energyInputsFinite) {
        ledger.relativeEnergyBalanceResidual = std::numeric_limits<double>::quiet_NaN();
        ledger.energyBalanceWithinTolerance = false;
    } else {
        const double maximumEnergyScaleJoules = std::max({
            std::abs(cooling.radiatedEnergyJoules),
            std::abs(cooling.absorbedEnergyJoules),
            std::abs(cooling.storedEnergyLossJoules),
        });
        if (maximumEnergyScaleJoules == 0.0) {
            ledger.relativeEnergyBalanceResidual = 0.0;
            ledger.energyBalanceWithinTolerance = ledger.energyBalanceResidualJoules == 0.0;
        } else {
            const double denominatorJoules =
                std::abs(cooling.radiatedEnergyJoules) > 0.0 ? cooling.radiatedEnergyJoules : maximumEnergyScaleJoules;
            ledger.relativeEnergyBalanceResidual = ledger.energyBalanceResidualJoules / denominatorJoules;
            ledger.energyBalanceWithinTolerance =
                std::isfinite(ledger.relativeEnergyBalanceResidual) &&
                std::abs(ledger.relativeEnergyBalanceResidual) < relativeEnergyBalanceTolerance;
        }
    }
    ledger.solidLidVolumeChangeCubicMeters = cooling.solidLidVolumeChangeCubicMeters;

    const std::size_t regionCount =
        std::min(cooling.surfaceTemperaturesKelvin.size(), sphereGrid.cellAreasSquareMeters.size());
    if (regionCount == 0U) {
        return ledger;
    }

    double minimumTemperatureKelvin = cooling.surfaceTemperaturesKelvin[0];
    double maximumTemperatureKelvin = cooling.surfaceTemperaturesKelvin[0];
    double areaWeightedTemperatureSum = 0.0;
    double totalAreaSquareMeters = 0.0;
    for (std::size_t regionIndex = 0U; regionIndex < regionCount; ++regionIndex) {
        const double temperatureKelvin = cooling.surfaceTemperaturesKelvin[regionIndex];
        const double cellAreaSquareMeters = sphereGrid.cellAreasSquareMeters[regionIndex];
        minimumTemperatureKelvin = std::min(minimumTemperatureKelvin, temperatureKelvin);
        maximumTemperatureKelvin = std::max(maximumTemperatureKelvin, temperatureKelvin);
        areaWeightedTemperatureSum += temperatureKelvin * cellAreaSquareMeters;
        totalAreaSquareMeters += cellAreaSquareMeters;
    }
    ledger.minimumSurfaceTemperatureKelvin = minimumTemperatureKelvin;
    ledger.maximumSurfaceTemperatureKelvin = maximumTemperatureKelvin;
    ledger.areaWeightedMeanSurfaceTemperatureKelvin =
        totalAreaSquareMeters > 0.0 ? areaWeightedTemperatureSum / totalAreaSquareMeters : 0.0;
    return ledger;
}

} // namespace derivean::simulation::planetConservation
