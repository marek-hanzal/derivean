#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-thermal/schema/ColumnThermalTotals.hpp"
#include "column-thermal/schema/ThermalEvolutionContext.hpp"
#include "column-thermal/schema/ThermalSubstepForcing.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <span>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnThermal::detail {

inline constexpr double initialHotAtmosphericSkinSubstepSeconds = 15.0;
inline constexpr double maximumSolidThermalSubstepSeconds = 0.5e6 * chronology::secondsPerJulianYear;
inline constexpr double postSolidificationSteamResolutionTemperatureKelvin = 340.0;

[[nodiscard]] ThermalSubstepForcing buildSingleThermalSubstepForcing(
    double substepBeginSeconds, double substepDurationSeconds, double presentSolarConstantWattsPerSquareMeter) noexcept;

[[nodiscard]] std::vector<ThermalSubstepForcing> buildThermalSubstepForcings(
    double beginSeconds, double durationSeconds, double presentSolarConstantWattsPerSquareMeter,
    bool needsThinLidResolution, bool hasActiveFluidLidMelt, double initialGreenhouseBlanketingFactor);

[[nodiscard]] std::shared_ptr<const std::vector<double>> acquireNormalizedLatitudeInsolationFactors(
    const world::voronoiSphere::VoronoiSphereGrid& grid);

void computeNormalizedLatitudeInsolationFactors(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                bool uniformInsolationControl, std::vector<double>& factorsOutput);

void populateThermalClimateCirculationFields(const planetColumns::PlanetColumns& columns, double evaluationSeconds,
                                             ThermalEvolutionContext& context, core::WorkQueue* workQueue,
                                             columnClimate::StepClimateTransferCache* stepClimateCache = nullptr);

void refreshCachedMagmaOceanLateralHeatFlux(const planetColumns::PlanetColumns& columns,
                                            ThermalEvolutionContext& context, double solarConstantWattsPerSquareMeter,
                                            double substepGreenhouseBlanketing, double substepInfraredOpticalDepth,
                                            double substepAtmosphericShortwaveAlbedo,
                                            double substepGlobalEffectiveBondAlbedo,
                                            std::span<const double> latitudeFactors,
                                            std::span<const double> activeSnowCover, core::WorkQueue* workQueue);

[[nodiscard]] const columnClimate::LateralClimateThermalForcing* refreshCachedLateralClimateForcing(
    const planetColumns::PlanetColumns& columns, ThermalEvolutionContext& context,
    double solarConstantWattsPerSquareMeter, double substepGreenhouseBlanketing, double substepInfraredOpticalDepth,
    double substepAtmosphericShortwaveAlbedo, double substepGlobalEffectiveBondAlbedo, double substepDurationSeconds,
    std::span<const double> latitudeFactors, std::span<const double> terrestrialSnowCoverFraction,
    bool hasPrecomputedSurfaceScan, core::WorkQueue* workQueue,
    columnClimate::StepClimateTransferCache* stepClimateCache = nullptr);

void prepareThermalColumnRadiativeInputsInto(const planetColumns::PlanetColumns& columns, double beginSeconds,
                                             double durationSeconds, std::vector<double>& latitudeFactorsOutput,
                                             ThermalEvolutionContext& contextOut, core::WorkQueue* workQueue,
                                             columnClimate::StepClimateTransferCache* stepClimateCache = nullptr);

[[nodiscard]] ThermalEvolutionContext prepareThermalColumnRadiativeInputs(
    const planetColumns::PlanetColumns& columns, double beginSeconds, double durationSeconds,
    std::vector<double>& latitudeFactorsOutput, core::WorkQueue* workQueue,
    columnClimate::StepClimateTransferCache* stepClimateCache = nullptr);

[[nodiscard]] ColumnThermalTotals evolveSingleThermalColumnSubstep(
    planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double totalSolidAngle,
    double coreAreaSquareMeters, double coreBoundaryLayerThicknessMeters, double mantleDepthMeters,
    double lowerMantleAdiabatMultiplier, double basaltTurbulentConvectiveBasePrefactor,
    double mantleTurbulentConvectiveBasePrefactor, double coreTemperatureKelvin, double rawLatitudeFactor,
    double localGreenhouseBlanketingFactor, double surfaceInfraredTransmission, double atmosphericShortwaveAlbedo,
    double meanBareBondAlbedo, double globalEffectiveBondAlbedo, double lateralHeatFluxWattsPerSquareMeter,
    double terrestrialSnowCoverFraction, bool atmosphereActive, const ThermalSubstepForcing& substep,
    double* deferredStratifiedCrustThicknessOut = nullptr,
    double* deferredEndMantleLiquidFractionOut = nullptr) noexcept;

[[nodiscard]] std::expected<double, std::string> advanceThermalColumnSubstep(
    planetColumns::PlanetColumns& columns, ThermalEvolutionContext& context, const ThermalSubstepForcing& substep,
    std::span<const double> latitudeFactors, std::size_t chunkSize, std::span<ColumnThermalTotals> chunkTotals,
    std::stop_token cancellation, core::WorkQueue* workQueue,
    columnClimate::StepClimateTransferCache* stepClimateCache = nullptr);

} // namespace derivean::simulation::columnThermal::detail
