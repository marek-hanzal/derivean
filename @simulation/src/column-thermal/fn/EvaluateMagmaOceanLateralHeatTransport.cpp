// Cohesive degree-2 atmospheric and magma-ocean lateral solar-heat redistribution evaluator (254 lines): owns
// baroclinic atmospheric diffusivity, surface-accessible magma-ocean horizontal diffusivity, and zero-sum flux closure.
#include "column-thermal/fn/EvaluateMagmaOceanLateralHeatTransport.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-thermal/constant/ColumnThermalConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnThermal {

double computeAtmosphericBaroclinicDiffusivityWattsPerKelvin(const planetColumns::PlanetColumns& columns,
                                                             bool atmosphereActive) noexcept {
    const double surfacePressurePascals = columns.atmosphere.surfacePressurePascals;
    if (!atmosphereActive || !(surfacePressurePascals > 0.0) || !std::isfinite(surfacePressurePascals)) {
        return 0.0;
    }
    const double gravityMetersPerSecondSquared = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double pressureBars = surfacePressurePascals / columnAtmosphere::standardAtmospherePascals;
    const double highPressureTaper =
        pressureBars > columnClimate::atmosphericHighPressureDiffusivityTransitionBars
            ? (1.0 / (1.0 + std::pow((pressureBars - columnClimate::atmosphericHighPressureDiffusivityTransitionBars) /
                                         columnClimate::atmosphericHighPressureDiffusivityScaleBars,
                                     2.0 / 3.0)))
            : 1.0;
    const double specificHeatAirJoulesPerKilogramKelvin =
        columnClimate::computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(columns.atmosphere);
    return (surfacePressurePascals / gravityMetersPerSecondSquared) * specificHeatAirJoulesPerKilogramKelvin *
           columnClimate::atmosphericBaroclinicEddyColumnMassFraction *
           columnClimate::atmosphericEddyThermalDiffusivitySquareMetersPerSecond * highPressureTaper;
}

double computeDegreeTwoRedistributionEfficiency(
    double horizontalDiffusivityWattsPerKelvin, double planetRadiusMeters,
    double radiativeLinearizedConductanceWattsPerSquareMeterKelvin) noexcept {
    if (!(horizontalDiffusivityWattsPerKelvin > 0.0) || !(planetRadiusMeters > 0.0) ||
        !(radiativeLinearizedConductanceWattsPerSquareMeterKelvin > 0.0)) {
        return 0.0;
    }
    const double degreeTwoConductanceWattsPerSquareMeterKelvin =
        (degreeTwoSphericalLaplacianEigenvalue * horizontalDiffusivityWattsPerKelvin) /
        (planetRadiusMeters * planetRadiusMeters);
    if (!std::isfinite(degreeTwoConductanceWattsPerSquareMeterKelvin)) {
        return 1.0;
    }
    return degreeTwoConductanceWattsPerSquareMeterKelvin /
           (degreeTwoConductanceWattsPerSquareMeterKelvin + radiativeLinearizedConductanceWattsPerSquareMeterKelvin);
}

double computeMagmaOceanHorizontalDiffusivityWattsPerKelvin(
    double crustLiquidFraction, double mantleTemperatureKelvin, double crustThicknessMeters, double mantleDepthMeters,
    double surfaceTemperatureKelvin, double crustTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double planetRadiusMeters, double absorbedSolarFluxWattsPerSquareMeter,
    double radiativeLinearizedConductanceWattsPerSquareMeterKelvin) noexcept {
    const double crustMobility = rheology::evaluateNormalizedMeltMobilityFactor(
        crustLiquidFraction, planetColumns::crustMeltPercolationThreshold, meltMobilityTransitionWidth);
    if (!(crustMobility > 0.0) || !(planetRadiusMeters > 0.0) ||
        !(radiativeLinearizedConductanceWattsPerSquareMeterKelvin > 0.0)) {
        return 0.0;
    }

    const double mantleLiquidFraction = planetColumns::mantleLiquidFractionFromTemperature(mantleTemperatureKelvin);
    const double mantleMobility = rheology::evaluateNormalizedMeltMobilityFactor(
        mantleLiquidFraction, planetColumns::crustMeltPercolationThreshold, meltMobilityTransitionWidth);
    const double effectiveMagmaDepthMeters =
        crustMobility * (std::max(crustThicknessMeters, 1.0) +
                         mantleMobility * mantleLiquidFraction * std::max(mantleDepthMeters, 0.0));
    if (!(effectiveMagmaDepthMeters > 0.0)) {
        return 0.0;
    }

    const double clampedSurfaceTemperatureKelvin =
        std::max(surfaceTemperatureKelvin, cosmicMicrowaveBackgroundTemperatureKelvin);
    const double outgoingRadiativeFluxWattsPerSquareMeter =
        0.25 * radiativeLinearizedConductanceWattsPerSquareMeterKelvin * clampedSurfaceTemperatureKelvin;
    const double buoyancyDrivingFluxWattsPerSquareMeter =
        std::max(outgoingRadiativeFluxWattsPerSquareMeter, std::max(absorbedSolarFluxWattsPerSquareMeter, 0.0));
    if (!(buoyancyDrivingFluxWattsPerSquareMeter > 0.0)) {
        return 0.0;
    }

    constexpr double magmaDensityKilogramsPerCubicMeter = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double magmaVolumetricHeatCapacityJoulesPerCubicMeterKelvin =
        magmaDensityKilogramsPerCubicMeter * planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double gravityMetersPerSecondSquared = std::max(surfaceGravityMetersPerSecondSquared, 0.05);
    // Solomatov (2000) Eq. 12 convective velocity scale paired with DeRivean Prandtl mixing-length eddy closure.
    const double convectiveVelocityMetersPerSecond =
        turbulentMagmaConvectiveVelocityPrefactor *
        std::cbrt((planetColumns::mantleThermalExpansionCoefficientPerKelvin * gravityMetersPerSecondSquared *
                   buoyancyDrivingFluxWattsPerSquareMeter * effectiveMagmaDepthMeters) /
                  magmaVolumetricHeatCapacityJoulesPerCubicMeterKelvin);
    const double mixingLengthMeters = std::min(effectiveMagmaDepthMeters, 0.5 * planetRadiusMeters);
    const double liquidViscosityPascalSeconds =
        computeLiquidSilicateViscosityPascalSeconds(std::max(clampedSurfaceTemperatureKelvin, crustTemperatureKelvin));
    const double reynoldsNumber =
        (magmaDensityKilogramsPerCubicMeter * convectiveVelocityMetersPerSecond * mixingLengthMeters) /
        std::max(liquidViscosityPascalSeconds, 1.0e-6);
    const double turbulentRegimeFactor = reynoldsNumber / (reynoldsNumber + turbulentMagmaEddyCriticalReynoldsNumber);
    const double eddyDiffusivitySquareMetersPerSecond = turbulentMagmaMixingLengthEddyCoefficient *
                                                        convectiveVelocityMetersPerSecond * mixingLengthMeters *
                                                        turbulentRegimeFactor;
    return magmaVolumetricHeatCapacityJoulesPerCubicMeterKelvin * effectiveMagmaDepthMeters *
           eddyDiffusivitySquareMetersPerSecond;
}

double computeMagmaOceanDegreeTwoRedistributionEfficiency(
    double crustLiquidFraction, double mantleTemperatureKelvin, double crustThicknessMeters, double mantleDepthMeters,
    double surfaceTemperatureKelvin, double crustTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double planetRadiusMeters, double absorbedSolarFluxWattsPerSquareMeter,
    double radiativeLinearizedConductanceWattsPerSquareMeterKelvin) noexcept {
    return computeDegreeTwoRedistributionEfficiency(
        computeMagmaOceanHorizontalDiffusivityWattsPerKelvin(
            crustLiquidFraction, mantleTemperatureKelvin, crustThicknessMeters, mantleDepthMeters,
            surfaceTemperatureKelvin, crustTemperatureKelvin, surfaceGravityMetersPerSecondSquared, planetRadiusMeters,
            absorbedSolarFluxWattsPerSquareMeter, radiativeLinearizedConductanceWattsPerSquareMeterKelvin),
        planetRadiusMeters, radiativeLinearizedConductanceWattsPerSquareMeterKelvin);
}

void evaluateMagmaOceanLateralHeatFlux(const planetColumns::PlanetColumns& columns, bool atmosphereActive,
                                       double mantleDepthMeters, double solarConstantWattsPerSquareMeter,
                                       double greenhouseBlanketingFactor, double atmosphericInfraredOpticalDepth,
                                       double atmosphericShortwaveAlbedo, double meanBareBondAlbedo,
                                       double globalEffectiveBondAlbedo, std::span<const double> latitudeFactors,
                                       std::span<const double> terrestrialSnowCoverFraction,
                                       std::vector<double>& absorbedSolarFluxScratch,
                                       std::vector<double>& redistributionEfficiencyScratch,
                                       std::vector<double>& lateralHeatFluxOutput, core::WorkQueue* workQueue) {
    const std::uint32_t count = columns.columnCount();
    lateralHeatFluxOutput.assign(count, 0.0);
    if (!columns.grid || count == 0U || columns.parameters.uniformInsolationControl) {
        return;
    }

    const auto& grid = *columns.grid;
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const double atmosphericDiffusivityWattsPerKelvin =
        computeAtmosphericBaroclinicDiffusivityWattsPerKelvin(columns, atmosphereActive);
    absorbedSolarFluxScratch.resize(count);
    redistributionEfficiencyScratch.resize(count);
    double* absorbedSolarData = absorbedSolarFluxScratch.data();
    double* efficiencyData = redistributionEfficiencyScratch.data();
    double* lateralHeatFluxData = lateralHeatFluxOutput.data();
    const double* latitudeFactorData = (latitudeFactors.size() == count) ? latitudeFactors.data() : nullptr;
    const double* snowCoverData =
        (terrestrialSnowCoverFraction.size() == count) ? terrestrialSnowCoverFraction.data() : nullptr;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightTotals(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightedSolarTotals(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<std::uint32_t> chunkParticipatingCounts(chunkCount, 0U);
    constexpr double stefanBoltzmannConstant = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared;

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWeightSum{};
            world::CompensatedSum localWeightedSolarSum{};
            std::uint32_t localParticipatingCount = 0U;
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const auto bulk =
                    planetColumns::computeColumnCrustBulkProperties(columns, static_cast<std::uint32_t>(columnIndex));
                const double basaltFraction = std::max(0.0, 1.0 - bulk.felsicMassFraction - bulk.ironMassFraction);
                const double bareEmissivity =
                    basaltFraction * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                    bulk.felsicMassFraction * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity +
                    bulk.ironMassFraction * thermodynamics::ironEquationOfState.surfaceThermalEmissivity;
                const double effectiveRadiativeEmissivity = computeColumnEffectiveRadiativeEmissivity(
                    bareEmissivity, atmosphericInfraredOpticalDepth, greenhouseBlanketingFactor, atmosphereActive);
                const double snowCover = snowCoverData != nullptr ? snowCoverData[columnIndex] : 0.0;
                const double bareBondAlbedo =
                    columnHydrosphere::computeColumnSurfaceBondAlbedoAtIndex(columns, columnIndex, snowCover);
                const double rawLatitudeFactor = latitudeFactorData != nullptr ? latitudeFactorData[columnIndex] : 1.0;
                const double absorbedSolarFluxWattsPerSquareMeter = computeColumnAbsorbedSolarFluxWattsPerSquareMeter(
                    solarConstantWattsPerSquareMeter, rawLatitudeFactor, bareBondAlbedo, atmosphericShortwaveAlbedo,
                    meanBareBondAlbedo, globalEffectiveBondAlbedo, atmosphereActive);

                const double surfaceTemperatureKelvin =
                    std::max(columns.surfaceTemperatureKelvin[columnIndex], cosmicMicrowaveBackgroundTemperatureKelvin);
                const double radiativeLinearizedConductance = 4.0 * effectiveRadiativeEmissivity *
                                                              stefanBoltzmannConstant * surfaceTemperatureKelvin *
                                                              surfaceTemperatureKelvin * surfaceTemperatureKelvin;
                // Parallel degree-2 pathways add diffusivities directly: G_tot = 6 * (D_atm + D_magma) / R^2.
                // Gate magma-ocean horizontal heat transport strictly on surface-accessible crustal melt so deep
                // lower-crustal partial melt beneath a cool thick solid lid never flattens bare surface insolation.
                const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                    surfaceTemperatureKelvin, columns.surfaceLiquidFraction[columnIndex],
                    columns.lithosphereThicknessMeters[columnIndex]);
                const double combinedEfficiency = computeDegreeTwoRedistributionEfficiency(
                    atmosphericDiffusivityWattsPerKelvin +
                        computeMagmaOceanHorizontalDiffusivityWattsPerKelvin(
                            surfaceAccessibleLiquidFraction, columns.mantleTemperatureKelvin[columnIndex],
                            bulk.totalThicknessMeters, mantleDepthMeters, surfaceTemperatureKelvin,
                            columns.crustTemperatureKelvin[columnIndex], surfaceGravityMetersPerSecondSquared,
                            planetRadiusMeters, absorbedSolarFluxWattsPerSquareMeter, radiativeLinearizedConductance),
                    planetRadiusMeters, radiativeLinearizedConductance);

                absorbedSolarData[columnIndex] = absorbedSolarFluxWattsPerSquareMeter;
                efficiencyData[columnIndex] = combinedEfficiency;
                const double redistributionWeight = grid.cellAreasSquareMeters[columnIndex] * combinedEfficiency;
                if (redistributionWeight > 0.0) {
                    world::accumulate(localWeightSum, redistributionWeight);
                    world::accumulate(localWeightedSolarSum,
                                      redistributionWeight * absorbedSolarFluxWattsPerSquareMeter);
                    ++localParticipatingCount;
                }
            }
            chunkWeightTotals[chunkIndex] = world::combined(localWeightSum);
            chunkWeightedSolarTotals[chunkIndex] = world::combined(localWeightedSolarSum);
            chunkParticipatingCounts[chunkIndex] = localParticipatingCount;
        });

    std::uint32_t totalParticipatingCount = 0U;
    for (const std::uint32_t chunkParticipating : chunkParticipatingCounts.span()) {
        totalParticipatingCount += chunkParticipating;
    }
    const double totalRedistributionWeight = planetColumns::sumDeterministicChunkTotals(chunkWeightTotals.span());
    if (totalParticipatingCount <= 1U || !(totalRedistributionWeight > 0.0)) {
        return;
    }
    const double totalWeightedSolarFlux = planetColumns::sumDeterministicChunkTotals(chunkWeightedSolarTotals.span());
    const double weightedMeanSolarFluxWattsPerSquareMeter = totalWeightedSolarFlux / totalRedistributionWeight;

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double efficiency = efficiencyData[columnIndex];
                lateralHeatFluxData[columnIndex] =
                    efficiency > 0.0
                        ? (efficiency * (weightedMeanSolarFluxWattsPerSquareMeter - absorbedSolarData[columnIndex]))
                        : 0.0;
            }
        });
}

} // namespace derivean::simulation::columnThermal
