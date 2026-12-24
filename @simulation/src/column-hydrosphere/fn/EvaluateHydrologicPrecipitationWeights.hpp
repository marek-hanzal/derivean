#pragma once

#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere::detail {

// Aerodynamic pressure-coupling factor scaling Clausius-Clapeyron evaporation in thin vs dense atmospheres.
[[nodiscard]] double computeEvaporationAerodynamicWindFactor(double surfacePressurePascals) noexcept;

// Physical Clausius-Clapeyron open-water/ice potential evaporation rate [m/s] (Held & Soden 2006; Trenberth et al.
// 2007; Wagner & Pruss 2002; Murphy & Koop 2005).
[[nodiscard]] double evaluatePotentialEvaporationMetersPerSecond(double surfaceTemperatureKelvin,
                                                                 double surfaceIceFraction,
                                                                 double aerodynamicWindFactor,
                                                                 double referenceSaturationPressurePascals) noexcept;

// Computes unnormalized gross precipitation weights over cool sub-boiling columns using finite-length L_moist = 2,500
// km screened-Helmholtz moisture transport (Trenberth 1998), Hadley/Ferrel/Polar convergence belts (Held & Soden
// 2006), and zonal trade/westerly orographic uplift & rain shadow (Roe 2005). Returns the compensated sum of weights.
[[nodiscard]] double computeGrossPrecipitationWeights(const planetColumns::PlanetColumns& columns,
                                                      std::span<const double> bedrockElevationMeters,
                                                      std::span<const std::uint8_t> subBoilingMask,
                                                      std::span<const double> evaporativeSourceField,
                                                      bool hasSpatialEvaporativeSource, double globalCondensateFlux,
                                                      std::vector<double>& grossPrecipitationWeightOut,
                                                      core::WorkQueue* workQueue);

// Distributes totalPrecipitableWaterMassKilograms across cool sub-boiling columns using finite-length L_moist = 2,500
// km horizontal moisture transport (Trenberth 1998), Hadley/Ferrel/Polar convergence belts (Held & Soden 2006), zonal
// trade/westerly orographic uplift & rain shadow (Roe 2005), and dimensionless Budyko P_gross - E_pot aridity closure
// so arid subtropical and rain-shadow basins remain dry while conserving 100% of H2O mass.
void distributeAtmosphericPrecipitationMass(
    const planetColumns::PlanetColumns& columns, std::span<const double> unloadedBedrockElevationMeters,
    std::span<const std::uint8_t> subBoilingMask, std::span<const double> evaporativeFluxKilogramsPerSquareMeter,
    std::span<const double> potentialEvaporationMetersPerSecond, double meanPotentialEvaporationMetersPerSecond,
    double totalSubBoilingArea, double totalEvaporatedMassKilograms, double globalCondensateMassKilograms,
    double totalPrecipitableWaterMassKilograms, std::vector<double>& routedColumnWaterMassInOut,
    core::WorkQueue* workQueue, double steadyPrecipitationVolumeRateCubicMetersPerSecond = 0.0,
    HydrosphereErosionClimateContext* erosionClimateOut = nullptr);

} // namespace derivean::simulation::columnHydrosphere::detail
