#pragma once

#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere::detail {

// Aerodynamic pressure-coupling factor scaling Clausius-Clapeyron evaporation in thin vs dense atmospheres.
[[nodiscard]] double computeEvaporationAerodynamicWindFactor(double surfacePressurePascals) noexcept;

// Modulates the pressure-coupled aerodynamic evaporation factor by local 2D 10 m surface wind speed when not in
// uniformInsolationControl: baseFactor * (0.45 + 0.55 * clamp(localWindSpeed / referenceWindSpeed, 0.2, 2.5)).
[[nodiscard]] double resolveColumnEvaporationAerodynamicFactor(
    double baseAerodynamicFactor, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    std::size_t columnIndex, bool hasSurfaceWater, bool uniformInsolationControl) noexcept;

// Physical Clausius-Clapeyron open-water/ice potential evaporation rate [m/s] (Held & Soden 2006; Trenberth et al.
// 2007; Wagner & Pruss 2002; Murphy & Koop 2005).
[[nodiscard]] double evaluatePotentialEvaporationMetersPerSecond(double surfaceTemperatureKelvin,
                                                                 double surfaceIceFraction,
                                                                 double aerodynamicWindFactor,
                                                                 double referenceSaturationPressurePascals) noexcept;

// Computes gross precipitation mass-flux weights over cool sub-boiling columns using the conservative 2D advective
// moisture transport PDE (Trenberth 1998; Smith & Barstad 2004; Roe 2005; Gill 1982; Hartmann 2016).
[[nodiscard]] double computeGrossPrecipitationWeights(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    std::span<const double> bedrockElevationMeters, std::span<const std::uint8_t> subBoilingMask,
    std::span<const double> evaporativeSourceFluxKilogramsPerSquareMeterPerSecond, bool hasSpatialEvaporativeSource,
    double globalCondensateFluxKilogramsPerSquareMeterPerSecond, std::vector<double>& grossPrecipitationWeightOut,
    core::WorkQueue* workQueue, double* grossToEvaporationRatioOut = nullptr,
    std::vector<float>* moistureWarmStartOut = nullptr);

// Distributes totalPrecipitableWaterMassKilograms across cool sub-boiling columns using conservative 2D advective
// atmospheric moisture transport and dimensionless Budyko P_gross - E_pot aridity closure so arid subtropical and
// rain-shadow basins remain dry while conserving 100% of H2O mass.
void distributeAtmosphericPrecipitationMass(
    planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    std::span<const double> unloadedBedrockElevationMeters, std::span<const std::uint8_t> subBoilingMask,
    std::span<const double> evaporativeFluxRateKilogramsPerSquareMeterPerSecond,
    std::span<const double> potentialEvaporationMetersPerSecond, double meanPotentialEvaporationMetersPerSecond,
    double totalSubBoilingArea, double totalEvaporatedMassKilograms, double globalCondensateMassKilograms,
    double totalPrecipitableWaterMassKilograms, std::vector<double>& routedColumnWaterMassInOut,
    core::WorkQueue* workQueue, double steadyPrecipitationVolumeRateCubicMetersPerSecond = 0.0,
    HydrosphereErosionClimateContext* erosionClimateOut = nullptr,
    columnClimate::StepClimateTransferCache* stepClimateCache = nullptr, double stepDurationSeconds = 0.0,
    bool borrowSurfaceWindFieldPointer = false);

// Finalizes terrestrial cryosphere fields (equilibriumSnowIceFraction, equilibriumGlacierFraction, and
// snowfallMassBalanceMetersPerSecond) on HydrosphereErosionClimateContext against post-routeBasinFillSpillMerge
// columns.waterMassKilograms and post-sea-ice surfaceTemperatureKelvin.
void finalizeHydrosphereTerrestrialCryosphereContext(const planetColumns::PlanetColumns& columns,
                                                     HydrosphereErosionClimateContext& erosionClimateContextInOut);

} // namespace derivean::simulation::columnHydrosphere::detail
