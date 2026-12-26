#include "column-hydrosphere/fn/EvaluateColumnSeaIceInternal.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnHydrosphere::detail {

ColumnSeaIceSample evaluateColumnSeaIceAtTemperature(double waterMassKilograms, double cellAreaSquareMeters,
                                                     bool molten, double surfaceTemperatureKelvin,
                                                     double basalHeatFluxWattsPerSquareMeter,
                                                     double temperateOceanCirculation,
                                                     double oceanBasalHeatFluxWattsPerSquareMeter) noexcept {
    if (!(waterMassKilograms > 0.0) || !(cellAreaSquareMeters > 0.0) || molten ||
        surfaceTemperatureKelvin >= seaIceFreezingOnsetTemperatureKelvin) {
        return {};
    }
    const double iceFraction =
        1.0 - math::evaluateSmoothStep(seaIceFullCoverTemperatureKelvin, seaIceFreezingOnsetTemperatureKelvin,
                                       surfaceTemperatureKelvin);
    const double freezingDeltaKelvin = std::max(0.0, seaIceFreezingOnsetTemperatureKelvin - surfaceTemperatureKelvin);
    const double basalHeatFlux =
        std::max(basalHeatFluxWattsPerSquareMeter, minimumGeothermalIceBaseHeatFluxWattsPerSquareMeter);
    const double localOceanHeatFlux = std::isfinite(oceanBasalHeatFluxWattsPerSquareMeter)
                                          ? std::max(0.0, oceanBasalHeatFluxWattsPerSquareMeter)
                                          : temperatePolarOceanHeatFluxWattsPerSquareMeter;
    const double effectiveBaseHeatFlux = basalHeatFlux + localOceanHeatFlux * temperateOceanCirculation;
    const double equilibriumThicknessMeters =
        (seaIceThermalConductivityWattsPerMeterKelvin * freezingDeltaKelvin) / effectiveBaseHeatFlux;
    const double targetIceMass =
        iceFraction * seaIceDensityKilogramsPerCubicMeter * cellAreaSquareMeters * equilibriumThicknessMeters;
    const double clampedIceMass = std::min(waterMassKilograms, std::max(0.0, targetIceMass));
    if (clampedIceMass > 0.0 && iceFraction > 0.0) {
        return ColumnSeaIceSample{.iceMassKilograms = clampedIceMass, .iceFraction = iceFraction};
    }
    return {};
}

ColumnSeaIceSample evaluateColumnSeaIceOverDuration(double waterMassKilograms, double cellAreaSquareMeters, bool molten,
                                                    double surfaceTemperatureKelvin,
                                                    double basalHeatFluxWattsPerSquareMeter,
                                                    double temperateOceanCirculation,
                                                    double oceanBasalHeatFluxWattsPerSquareMeter,
                                                    double priorIceMassKilograms, double priorIceFraction,
                                                    double durationSeconds) noexcept {
    const ColumnSeaIceSample equilibrium = evaluateColumnSeaIceAtTemperature(
        waterMassKilograms, cellAreaSquareMeters, molten, surfaceTemperatureKelvin, basalHeatFluxWattsPerSquareMeter,
        temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter);
    if (!(durationSeconds > 0.0) || !std::isfinite(durationSeconds)) {
        return equilibrium;
    }
    if (!(waterMassKilograms > 0.0) || !(cellAreaSquareMeters > 0.0) || molten) {
        return {};
    }

    const double currentIceMass = std::clamp(priorIceMassKilograms, 0.0, waterMassKilograms);
    const double currentIceFraction =
        currentIceMass > 0.0
            ? (priorIceFraction > 0.0 ? std::clamp(priorIceFraction, 0.0, 1.0)
                                      : (equilibrium.iceFraction > 0.0 ? equilibrium.iceFraction : 1.0))
            : 0.0;

    const double iceMassPerMeterThickness = cellAreaSquareMeters * seaIceDensityKilogramsPerCubicMeter;
    const double currentFloeThicknessMeters = (currentIceFraction > 0.0 && iceMassPerMeterThickness > 0.0)
                                                  ? (currentIceMass / (currentIceFraction * iceMassPerMeterThickness))
                                                  : 0.0;
    const double effectiveConductionThicknessMeters =
        std::max(currentFloeThicknessMeters, seaIceMinimumLeadConductionThicknessMeters);

    // Stefan (1891) / Maykut & Untersteiner (1971) / Maykut (1978) finite-time conductive freeze and surface+basal
    // melt bounds integrated strictly over the active ice-covered floe area (currentIceFraction * A for melting,
    // max(currentIceFraction, equilibrium.iceFraction) * A for freezing). Both mass bounds are monotonically
    // non-increasing in surfaceTemperatureKelvin, preserving strict monotonicity for coupled fusion bisection.
    const double freezingDeltaKelvin = std::max(0.0, seaIceFreezingOnsetTemperatureKelvin - surfaceTemperatureKelvin);
    const double warmingDeltaKelvin = std::max(0.0, surfaceTemperatureKelvin - seaIceFreezingOnsetTemperatureKelvin);
    const double basalHeatFlux =
        std::max(basalHeatFluxWattsPerSquareMeter, minimumGeothermalIceBaseHeatFluxWattsPerSquareMeter);
    const double localOceanHeatFlux = std::isfinite(oceanBasalHeatFluxWattsPerSquareMeter)
                                          ? std::max(0.0, oceanBasalHeatFluxWattsPerSquareMeter)
                                          : temperatePolarOceanHeatFluxWattsPerSquareMeter;
    const double effectiveBaseHeatFlux = basalHeatFlux + localOceanHeatFlux * temperateOceanCirculation;

    const double maximumFreezingFluxWattsPerSquareMeter =
        (seaIceThermalConductivityWattsPerMeterKelvin * freezingDeltaKelvin) / effectiveConductionThicknessMeters;
    const double maximumMeltingFluxWattsPerSquareMeter =
        effectiveBaseHeatFlux + seaIceAirSeaHeatTransferCoefficientWattsPerSquareMeterKelvin * warmingDeltaKelvin;
    const double massPerFluxFactor =
        (cellAreaSquareMeters * durationSeconds) / waterLatentHeatOfFusionJoulesPerKilogram;
    const double activeFreezingAreaFraction = std::max(currentIceFraction, equilibrium.iceFraction);
    const double maximumFreezeMassKilograms =
        activeFreezingAreaFraction * maximumFreezingFluxWattsPerSquareMeter * massPerFluxFactor;
    const double maximumMeltMassKilograms =
        currentIceFraction * maximumMeltingFluxWattsPerSquareMeter * massPerFluxFactor;

    const double lowerMassBoundKilograms = std::max(0.0, currentIceMass - maximumMeltMassKilograms);
    const double upperMassBoundKilograms = std::min(waterMassKilograms, currentIceMass + maximumFreezeMassKilograms);
    const double nextIceMassKilograms =
        std::clamp(equilibrium.iceMassKilograms, lowerMassBoundKilograms, upperMassBoundKilograms);
    if (!(nextIceMassKilograms > 0.0)) {
        return {};
    }

    const double equilibriumFloeThicknessMeters =
        (equilibrium.iceFraction > 0.0 && iceMassPerMeterThickness > 0.0)
            ? (equilibrium.iceMassKilograms / (equilibrium.iceFraction * iceMassPerMeterThickness))
            : 0.0;
    const double coverScaleThicknessMeters =
        std::max({currentFloeThicknessMeters, equilibriumFloeThicknessMeters, seaIceCoverConsolidationThicknessMeters});
    const double inverseVolumetricFusionLatentHeat =
        1.0 / (seaIceDensityKilogramsPerCubicMeter * waterLatentHeatOfFusionJoulesPerKilogram);
    const double maximumThicknessChangeMeters =
        (equilibrium.iceFraction >= currentIceFraction ? maximumFreezingFluxWattsPerSquareMeter
                                                       : maximumMeltingFluxWattsPerSquareMeter) *
        durationSeconds * inverseVolumetricFusionLatentHeat;
    const double maximumFractionDelta = maximumThicknessChangeMeters / coverScaleThicknessMeters;
    double nextIceFraction = std::clamp(currentIceFraction + std::clamp(equilibrium.iceFraction - currentIceFraction,
                                                                        -maximumFractionDelta, maximumFractionDelta),
                                        0.0, 1.0);
    if (!(nextIceFraction > 0.0)) {
        nextIceFraction =
            std::clamp((nextIceMassKilograms / iceMassPerMeterThickness) / coverScaleThicknessMeters, 1.0e-12, 1.0);
    }
    return ColumnSeaIceSample{.iceMassKilograms = nextIceMassKilograms, .iceFraction = nextIceFraction};
}

} // namespace derivean::simulation::columnHydrosphere::detail
