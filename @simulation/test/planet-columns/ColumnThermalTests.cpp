// Cohesive magma-ocean and hot-atmosphere lateral heat redistribution regression suite (1100 lines): verifies zero-sum
// lateral energy conservation, non-negative downwelling forcing, solid airless invariance, partial melt pool isolation,
// uniform-insolation control invariance, surface-accessible fluid-lid gating and warm lower-crust fast path, 1T == 4T
// bitwise parity, and elimination of the early magma-ocean polar mantle imprint and polar continent lock-in.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/EvaluateMagmaOceanLateralHeatTransport.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {

struct PolarThermalAndContinentSummary {
    double polarMinusEquatorialMantleKelvin = 0.0;
    double polarFelsicMassShareAboveFortyFiveDegrees = 0.0;
    double felsicMassSecondLegendre = 0.0;
    double totalFelsicMassKilograms = 0.0;
    double protoContinentAreaFraction = 0.0;
};

[[nodiscard]] bool doubleBuffersBitwiseEqual(const std::vector<double>& first,
                                             const std::vector<double>& second) noexcept {
    return first.size() == second.size() &&
           (first.empty() || std::memcmp(first.data(), second.data(), first.size() * sizeof(double)) == 0);
}

[[nodiscard]] PolarThermalAndContinentSummary summarizePolarThermalAndContinentState(
    const planetColumns::PlanetColumns& columns) noexcept {
    constexpr double sineThirtyDegrees = 0.5;
    constexpr double sineFortyFiveDegrees = 0.7071067811865475;
    constexpr double sineSixtyDegrees = 0.8660254037844386;

    const auto& grid = *columns.grid;
    const std::uint32_t count = columns.columnCount();
    double polarMantleSum = 0.0;
    double polarSolidAngle = 0.0;
    double equatorialMantleSum = 0.0;
    double equatorialSolidAngle = 0.0;
    double totalAreaSquareMeters = 0.0;
    double totalProtoContinentAreaSquareMeters = 0.0;
    double totalFelsicMassKilograms = 0.0;
    double polarFelsicMassKilograms = 0.0;
    double felsicSecondLegendreSum = 0.0;

    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
        const double sineLatitude = std::clamp(grid.cellDirections[columnIndex].coordinateY, -1.0, 1.0);
        const double absoluteSine = std::abs(sineLatitude);
        const double secondLegendrePolynomial = 0.5 * (3.0 * sineLatitude * sineLatitude - 1.0);

        totalAreaSquareMeters += areaSquareMeters;
        if (absoluteSine >= sineSixtyDegrees) {
            polarMantleSum += solidAngle * columns.mantleTemperatureKelvin[columnIndex];
            polarSolidAngle += solidAngle;
        } else if (absoluteSine <= sineThirtyDegrees) {
            equatorialMantleSum += solidAngle * columns.mantleTemperatureKelvin[columnIndex];
            equatorialSolidAngle += solidAngle;
        }

        const double felsicMass = columns.felsicMassKilograms[columnIndex];
        totalFelsicMassKilograms += felsicMass;
        felsicSecondLegendreSum += felsicMass * secondLegendrePolynomial;
        if (absoluteSine >= sineFortyFiveDegrees) {
            polarFelsicMassKilograms += felsicMass;
        }

        if (columns.felsicThicknessMeters[columnIndex] >= 1'000.0) {
            totalProtoContinentAreaSquareMeters += areaSquareMeters;
        }
    }

    return PolarThermalAndContinentSummary{
        .polarMinusEquatorialMantleKelvin =
            (polarSolidAngle > 0.0 ? (polarMantleSum / polarSolidAngle) : 0.0) -
            (equatorialSolidAngle > 0.0 ? (equatorialMantleSum / equatorialSolidAngle) : 0.0),
        .polarFelsicMassShareAboveFortyFiveDegrees =
            totalFelsicMassKilograms > 0.0 ? (polarFelsicMassKilograms / totalFelsicMassKilograms) : 0.0,
        .felsicMassSecondLegendre =
            totalFelsicMassKilograms > 0.0 ? (felsicSecondLegendreSum / totalFelsicMassKilograms) : 0.0,
        .totalFelsicMassKilograms = totalFelsicMassKilograms,
        .protoContinentAreaFraction =
            totalAreaSquareMeters > 0.0 ? (totalProtoContinentAreaSquareMeters / totalAreaSquareMeters) : 0.0,
    };
}

void setSolidAirlessThermalState(planetColumns::PlanetColumns& columns, double surfaceTemperatureKelvin,
                                 double mantleTemperatureKelvin) {
    const std::uint32_t count = columns.columnCount();
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        columns.surfaceTemperatureKelvin[columnIndex] = surfaceTemperatureKelvin;
        columns.crustTemperatureKelvin[columnIndex] = surfaceTemperatureKelvin;
        columns.mantleTemperatureKelvin[columnIndex] = mantleTemperatureKelvin;
        columns.surfaceLiquidFraction[columnIndex] = 0.0;
        columns.lithosphereThicknessMeters[columnIndex] = 75'000.0;
        const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, columnIndex);
        columns.crustInternalEnergyJoules[columnIndex] =
            bulk.totalMassKilograms * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                          surfaceTemperatureKelvin, bulk.felsicMassFraction, bulk.ironMassFraction);
        columns.mantleInternalEnergyJoules[columnIndex] =
            columns.mantleMassKilograms[columnIndex] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin);
    }
}

void checkMagmaOceanRedistributionLawsAndZeroSumConservation(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = true;
    parameters.enableBolideBombardment = false;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L3 magma-ocean fixture initializes for lateral heat redistribution law checks");
    if (!initialized) {
        return;
    }
    const auto& columns = *initialized;
    const auto& grid = *columns.grid;
    const double planetRadiusMeters = grid.planetRadiusMeters;
    const double mantleDepthMeters =
        std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);

    // 1. Analytical degree-2 atmospheric and magma-ocean efficiencies across physical regimes.
    requireSimulationCondition(
        failures, columnThermal::computeAtmosphericBaroclinicDiffusivityWattsPerKelvin(columns, false) == 0.0,
        "Inactive atmosphere produces exact 0.0 atmospheric baroclinic diffusivity");
    const double atmosphericDiffusivity =
        columnThermal::computeAtmosphericBaroclinicDiffusivityWattsPerKelvin(columns, true);
    const auto radiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
        columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared, 2400.0, 0.08, 0.0);
    const double effectiveEmissivity = columnThermal::computeColumnEffectiveRadiativeEmissivity(
        0.94, radiative.infraredOpticalDepth, radiative.greenhouseBlanketingFactor, true);
    const double hotRadiativeConductance = 4.0 * effectiveEmissivity *
                                           material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * 2400.0 *
                                           2400.0 * 2400.0;
    const double hotAtmosphereEfficiency = columnThermal::computeDegreeTwoRedistributionEfficiency(
        atmosphericDiffusivity, planetRadiusMeters, hotRadiativeConductance);
    const double solidCrustMagmaEfficiency = columnThermal::computeMagmaOceanDegreeTwoRedistributionEfficiency(
        0.0, 2400.0, 7000.0, mantleDepthMeters, 2400.0, 2400.0, columns.parameters.surfaceGravityMetersPerSecondSquared,
        planetRadiusMeters, 200.0, 1500.0);
    const double deepVacuumMagmaEfficiency = columnThermal::computeMagmaOceanDegreeTwoRedistributionEfficiency(
        1.0, 2400.0, 7000.0, mantleDepthMeters, 2400.0, 2400.0, columns.parameters.surfaceGravityMetersPerSecondSquared,
        planetRadiusMeters, 200.0, 2900.0);
    const double shallowCrustMeltEfficiency = columnThermal::computeMagmaOceanDegreeTwoRedistributionEfficiency(
        1.0, 1500.0, 7000.0, mantleDepthMeters, 1500.0, 1500.0, columns.parameters.surfaceGravityMetersPerSecondSquared,
        planetRadiusMeters, 200.0, 720.0);

    if (currentTest.verbose) {
        std::printf("  [columnThermal-efficiencies] P_atm=%.2f bar G=%.2f D_atm=%.3e B_rad=%.3f chi_atm=%.6f "
                    "chi_solid=%.6f chi_deep=%.6f chi_shallow=%.6f\n",
                    columns.atmosphere.surfacePressurePascals / 101'325.0, radiative.greenhouseBlanketingFactor,
                    atmosphericDiffusivity, hotRadiativeConductance, hotAtmosphereEfficiency, solidCrustMagmaEfficiency,
                    deepVacuumMagmaEfficiency, shallowCrustMeltEfficiency);
    }

    const double expectedHotAtmosphereEfficiency =
        (6.0 * atmosphericDiffusivity / (planetRadiusMeters * planetRadiusMeters)) /
        (6.0 * atmosphericDiffusivity / (planetRadiusMeters * planetRadiusMeters) + hotRadiativeConductance);
    requireSimulationNear(failures, "Analytical degree-2 atmospheric redistribution efficiency",
                          hotAtmosphereEfficiency, expectedHotAtmosphereEfficiency, 1.0e-12, "dimensionless");
    const double magmaDiffusivity = columnThermal::computeMagmaOceanHorizontalDiffusivityWattsPerKelvin(
        1.0, 2400.0, 7000.0, mantleDepthMeters, 2400.0, 2400.0, columns.parameters.surfaceGravityMetersPerSecondSquared,
        planetRadiusMeters, 200.0, hotRadiativeConductance);
    const double parallelCombinedEfficiency = columnThermal::computeDegreeTwoRedistributionEfficiency(
        atmosphericDiffusivity + magmaDiffusivity, planetRadiusMeters, hotRadiativeConductance);
    const double expectedParallelCombinedEfficiency =
        (6.0 * (atmosphericDiffusivity + magmaDiffusivity) / (planetRadiusMeters * planetRadiusMeters)) /
        (6.0 * (atmosphericDiffusivity + magmaDiffusivity) / (planetRadiusMeters * planetRadiusMeters) +
         hotRadiativeConductance);
    requireSimulationNear(failures, "Exact parallel degree-2 atmosphere + magma diffusivity efficiency",
                          parallelCombinedEfficiency, expectedParallelCombinedEfficiency, 1.0e-12, "dimensionless");
    requireSimulationCondition(
        failures,
        hotAtmosphereEfficiency > 0.90 && hotAtmosphereEfficiency < 1.0 && solidCrustMagmaEfficiency == 0.0 &&
            deepVacuumMagmaEfficiency > 0.99 && deepVacuumMagmaEfficiency < 1.0 && shallowCrustMeltEfficiency > 0.0 &&
            shallowCrustMeltEfficiency < 0.05,
        "Degree-2 atmospheric and magma-ocean efficiencies match physical limits (dense hot atmosphere > 0.90, solid "
        "crust exact 0.0, deep vacuum magma ocean > 0.99, shallow crust melt bounded)");

    // 2. Direct zero-sum conservation, non-negative forcing, homogenization, and 1T == 4T bitwise parity on both
    //    atmospheric magma ocean and vacuum magma ocean.
    std::vector<double> latitudeFactors;
    columnThermal::detail::computeNormalizedLatitudeInsolationFactors(grid, false, latitudeFactors);
    const double solarConstant =
        columnThermal::solarConstantAtElapsedSeconds(columns.parameters.presentSolarConstantWattsPerSquareMeter, 0.0);

    for (const bool testAtmosphereActive : {true, false}) {
        const double greenhouseFactor = testAtmosphereActive ? radiative.greenhouseBlanketingFactor : 1.0;
        const double infraredOpticalDepth = testAtmosphereActive ? radiative.infraredOpticalDepth : 0.0;
        const double shortwaveAlbedo = testAtmosphereActive ? radiative.atmosphericShortwaveAlbedo : 0.0;
        const double effectiveBondAlbedo = testAtmosphereActive ? radiative.effectiveBondAlbedo : 0.08;

        std::vector<double> absorbedSolarSingle;
        std::vector<double> efficiencySingle;
        std::vector<double> lateralFluxSingle;
        columnThermal::evaluateMagmaOceanLateralHeatFlux(
            columns, testAtmosphereActive, mantleDepthMeters, solarConstant, greenhouseFactor, infraredOpticalDepth,
            shortwaveAlbedo, 0.08, effectiveBondAlbedo, latitudeFactors, {}, absorbedSolarSingle, efficiencySingle,
            lateralFluxSingle, nullptr);

        std::vector<double> absorbedSolarParallel;
        std::vector<double> efficiencyParallel;
        std::vector<double> lateralFluxParallel;
        columnThermal::evaluateMagmaOceanLateralHeatFlux(
            columns, testAtmosphereActive, mantleDepthMeters, solarConstant, greenhouseFactor, infraredOpticalDepth,
            shortwaveAlbedo, 0.08, effectiveBondAlbedo, latitudeFactors, {}, absorbedSolarParallel, efficiencyParallel,
            lateralFluxParallel, &workQueue);

        world::CompensatedSum netLateralPowerSum{};
        world::CompensatedSum totalSolarPowerSum{};
        double minimumEffectiveForcing = std::numeric_limits<double>::infinity();
        double minimumBareSolar = std::numeric_limits<double>::infinity();
        double maximumBareSolar = -std::numeric_limits<double>::infinity();
        double minimumRedistributedSolar = std::numeric_limits<double>::infinity();
        double maximumRedistributedSolar = -std::numeric_limits<double>::infinity();

        for (std::uint32_t columnIndex = 0U; columnIndex < columns.columnCount(); ++columnIndex) {
            const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
            const double solarFlux = absorbedSolarSingle[columnIndex];
            const double effectiveForcing = solarFlux + lateralFluxSingle[columnIndex];
            world::accumulate(netLateralPowerSum, areaSquareMeters * lateralFluxSingle[columnIndex]);
            world::accumulate(totalSolarPowerSum, areaSquareMeters * solarFlux);
            minimumEffectiveForcing = std::min(minimumEffectiveForcing, effectiveForcing);
            minimumBareSolar = std::min(minimumBareSolar, solarFlux);
            maximumBareSolar = std::max(maximumBareSolar, solarFlux);
            minimumRedistributedSolar = std::min(minimumRedistributedSolar, effectiveForcing);
            maximumRedistributedSolar = std::max(maximumRedistributedSolar, effectiveForcing);
        }

        const double relativeZeroSumError =
            std::abs(world::combined(netLateralPowerSum)) / std::max(world::combined(totalSolarPowerSum), 1.0);
        const double bareSolarSpread = maximumBareSolar - minimumBareSolar;
        const double redistributedSpread = maximumRedistributedSolar - minimumRedistributedSolar;
        const bool bitwiseEqual = doubleBuffersBitwiseEqual(lateralFluxSingle, lateralFluxParallel);

        if (currentTest.verbose) {
            std::printf("  [columnThermal-core atm=%d] zeroSumRel=%.3e bareSpread=%.2f W/m^2 postSpread=%.3f W/m^2 "
                        "minForce=%.2f bitwise=%d\n",
                        testAtmosphereActive ? 1 : 0, relativeZeroSumError, bareSolarSpread, redistributedSpread,
                        minimumEffectiveForcing, bitwiseEqual ? 1 : 0);
        }
        requireSimulationCondition(
            failures,
            relativeZeroSumError < 1.0e-12 && minimumEffectiveForcing >= 0.0 && bareSolarSpread > 50.0 &&
                redistributedSpread < 0.02 * bareSolarSpread && bitwiseEqual,
            "Magma-ocean lateral heat flux conserves global zero-sum (< 1e-12), keeps S_i + q_lat,i >= 0, "
            "homogenizes latitude insolation contrast (> 98%), and preserves exact 1T == 4T bitwise parity");
    }
}

void checkSolidAirlessPartialMeltAndUniformBounds(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters airlessParameters{};
    airlessParameters.seed = 0U;
    airlessParameters.subdivisionLevel = 2U;
    airlessParameters.mixingAmplitude = 0.0;
    airlessParameters.enableAtmosphere = false;
    airlessParameters.enableBolideBombardment = false;
    airlessParameters.uniformInsolationControl = false;
    auto initialized = planetEvolution::initializePlanetColumns(airlessParameters);
    requireSimulationCondition(failures, initialized.has_value(), "Solid airless L2 fixture initializes");
    if (!initialized) {
        return;
    }
    auto solidAirless = std::move(*initialized);
    setSolidAirlessThermalState(solidAirless, 250.0, 1500.0);

    const auto& grid = *solidAirless.grid;
    const double mantleDepthMeters =
        std::max(1000.0, solidAirless.parameters.referenceRadiusMeters - solidAirless.core.radiusMeters);
    const double solarConstant = solidAirless.parameters.presentSolarConstantWattsPerSquareMeter;
    std::vector<double> latitudeFactors;
    columnThermal::detail::computeNormalizedLatitudeInsolationFactors(grid, false, latitudeFactors);

    // 1. Solid airless world: bit-exact 0.0 lateral flux on every column and preserved bare latitude contrast.
    std::vector<double> absorbedSolarScratch;
    std::vector<double> efficiencyScratch;
    std::vector<double> lateralHeatFlux;
    columnThermal::evaluateMagmaOceanLateralHeatFlux(solidAirless, false, mantleDepthMeters, solarConstant, 1.0, 0.0,
                                                     0.0, 0.08, 0.08, latitudeFactors, {}, absorbedSolarScratch,
                                                     efficiencyScratch, lateralHeatFlux, &workQueue);
    bool allSolidAirlessZero = true;
    for (const double flux : lateralHeatFlux) {
        allSolidAirlessZero &= (flux == 0.0);
    }

    const auto beforeAirless = solidAirless;
    const time::PhysicalInterval equilibrationInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto evolvedAirless = columnThermal::evolveColumnThermal(solidAirless, equilibrationInterval, {}, &workQueue);
    const auto verifiedAirless = planetColumns::verifyPlanetColumnStep(beforeAirless, solidAirless, &workQueue);
    double minimumAirlessSurfaceKelvin = std::numeric_limits<double>::infinity();
    double maximumAirlessSurfaceKelvin = -std::numeric_limits<double>::infinity();
    for (const double temperatureKelvin : solidAirless.surfaceTemperatureKelvin) {
        minimumAirlessSurfaceKelvin = std::min(minimumAirlessSurfaceKelvin, temperatureKelvin);
        maximumAirlessSurfaceKelvin = std::max(maximumAirlessSurfaceKelvin, temperatureKelvin);
    }
    requireSimulationCondition(
        failures,
        allSolidAirlessZero && evolvedAirless.has_value() && verifiedAirless.has_value() &&
            (maximumAirlessSurfaceKelvin - minimumAirlessSurfaceKelvin) > 30.0,
        "Solid airless body yields exact 0.0 lateral heat flux, preserves full bare latitude insolation contrast "
        "(> 30 K), and closes step balance cleanly");

    // 2. Single isolated molten cell on solid airless body -> exact 0.0 everywhere.
    auto isolatedMelt = beforeAirless;
    isolatedMelt.surfaceLiquidFraction[0U] = 1.0;
    isolatedMelt.surfaceTemperatureKelvin[0U] = 1600.0;
    isolatedMelt.crustTemperatureKelvin[0U] = 1600.0;
    columnThermal::evaluateMagmaOceanLateralHeatFlux(isolatedMelt, false, mantleDepthMeters, solarConstant, 1.0, 0.0,
                                                     0.0, 0.08, 0.08, latitudeFactors, {}, absorbedSolarScratch,
                                                     efficiencyScratch, lateralHeatFlux, &workQueue);
    bool allIsolatedMeltZero = true;
    for (const double flux : lateralHeatFlux) {
        allIsolatedMeltZero &= (flux == 0.0);
    }
    requireSimulationCondition(failures, allIsolatedMeltZero,
                               "Single isolated molten cell on a solid airless body produces exact 0.0 lateral flux");

    // 3. Multi-cell partial melt pool on solid airless body -> solid cells exact 0.0, molten cells zero-sum.
    auto partialMelt = beforeAirless;
    std::vector<std::uint32_t> moltenCells;
    for (std::uint32_t columnIndex = 0U; columnIndex < partialMelt.columnCount(); columnIndex += 20U) {
        partialMelt.surfaceLiquidFraction[columnIndex] = 1.0;
        partialMelt.surfaceTemperatureKelvin[columnIndex] = 1600.0;
        partialMelt.crustTemperatureKelvin[columnIndex] = 1600.0;
        moltenCells.push_back(columnIndex);
    }
    columnThermal::evaluateMagmaOceanLateralHeatFlux(partialMelt, false, mantleDepthMeters, solarConstant, 1.0, 0.0,
                                                     0.0, 0.08, 0.08, latitudeFactors, {}, absorbedSolarScratch,
                                                     efficiencyScratch, lateralHeatFlux, &workQueue);
    bool solidCellsUntouched = true;
    double maximumMoltenFluxMagnitude = 0.0;
    world::CompensatedSum partialNetPowerSum{};
    world::CompensatedSum partialSolarPowerSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < partialMelt.columnCount(); ++columnIndex) {
        const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
        if (partialMelt.surfaceLiquidFraction[columnIndex] == 0.0) {
            solidCellsUntouched &= (lateralHeatFlux[columnIndex] == 0.0);
        } else {
            maximumMoltenFluxMagnitude = std::max(maximumMoltenFluxMagnitude, std::abs(lateralHeatFlux[columnIndex]));
            world::accumulate(partialNetPowerSum, areaSquareMeters * lateralHeatFlux[columnIndex]);
            world::accumulate(partialSolarPowerSum, areaSquareMeters * absorbedSolarScratch[columnIndex]);
        }
    }
    const double partialRelativeZeroSum =
        std::abs(world::combined(partialNetPowerSum)) / std::max(world::combined(partialSolarPowerSum), 1.0);
    requireSimulationCondition(
        failures, solidCellsUntouched && maximumMoltenFluxMagnitude > 0.0 && partialRelativeZeroSum < 1.0e-12,
        "Partial airless impact melt pool leaves all solid cells at exact 0.0 and conserves exact zero-sum among "
        "molten cells (< 1e-12)");

    // 3b. Airless planet with deep lower-crustal partial melt beneath a cool thick solid lid (250 K, 80 km): magma
    //     ocean lateral solar transport stays exact 0.0 and bare latitude insolation contrast (> 30 K) is preserved.
    auto deepLowerCrustMeltAirless = beforeAirless;
    for (std::uint32_t columnIndex = 0U; columnIndex < deepLowerCrustMeltAirless.columnCount(); ++columnIndex) {
        deepLowerCrustMeltAirless.surfaceTemperatureKelvin[columnIndex] = 250.0;
        deepLowerCrustMeltAirless.lithosphereThicknessMeters[columnIndex] = 80'000.0;
        deepLowerCrustMeltAirless.crustTemperatureKelvin[columnIndex] = 1500.0;
        deepLowerCrustMeltAirless.surfaceLiquidFraction[columnIndex] = 0.60;
    }
    columnThermal::evaluateMagmaOceanLateralHeatFlux(
        deepLowerCrustMeltAirless, false, mantleDepthMeters, solarConstant, 1.0, 0.0, 0.0, 0.08, 0.08, latitudeFactors,
        {}, absorbedSolarScratch, efficiencyScratch, lateralHeatFlux, &workQueue);
    bool allDeepLowerCrustMeltFluxZero = true;
    for (const double flux : lateralHeatFlux) {
        allDeepLowerCrustMeltFluxZero &= (flux == 0.0);
    }
    const auto evolvedDeepMeltAirless =
        columnThermal::evolveColumnThermal(deepLowerCrustMeltAirless, equilibrationInterval, {}, &workQueue);
    double minimumDeepMeltSurfaceKelvin = std::numeric_limits<double>::infinity();
    double maximumDeepMeltSurfaceKelvin = -std::numeric_limits<double>::infinity();
    for (const double temperatureKelvin : deepLowerCrustMeltAirless.surfaceTemperatureKelvin) {
        minimumDeepMeltSurfaceKelvin = std::min(minimumDeepMeltSurfaceKelvin, temperatureKelvin);
        maximumDeepMeltSurfaceKelvin = std::max(maximumDeepMeltSurfaceKelvin, temperatureKelvin);
    }
    requireSimulationCondition(
        failures,
        allDeepLowerCrustMeltFluxZero && evolvedDeepMeltAirless.has_value() &&
            (maximumDeepMeltSurfaceKelvin - minimumDeepMeltSurfaceKelvin) > 30.0,
        "Deep lower-crustal melt beneath a cool 80 km lid produces exact 0.0 magma-ocean lateral solar flux and "
        "preserves > 30 K airless latitude insolation contrast");

    // 4. uniformInsolationControl == true -> exact 0.0 even with hot atmosphere and full global melt.
    planetColumns::PlanetParameters uniformParameters{};
    uniformParameters.seed = 42U;
    uniformParameters.subdivisionLevel = 2U;
    uniformParameters.enableAtmosphere = true;
    uniformParameters.uniformInsolationControl = true;
    auto uniformInitialized = planetEvolution::initializePlanetColumns(uniformParameters);
    requireSimulationCondition(failures, uniformInitialized.has_value(),
                               "Uniform insolation molten fixture initializes");
    if (uniformInitialized) {
        columnThermal::evaluateMagmaOceanLateralHeatFlux(
            *uniformInitialized, true, mantleDepthMeters, solarConstant, 500.0, 50.0, 0.1, 0.08, 0.18, latitudeFactors,
            {}, absorbedSolarScratch, efficiencyScratch, lateralHeatFlux, &workQueue);
        bool allUniformZero = true;
        for (const double flux : lateralHeatFlux) {
            allUniformZero &= (flux == 0.0);
        }
        requireSimulationCondition(failures, allUniformZero,
                                   "uniformInsolationControl == true yields exact 0.0 magma-ocean lateral heat flux");
    }
}

void checkSurfaceAccessibleFluidLidAndWarmLowerCrustFastPath(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L3 Earth initializes for surface-accessible fluid-lid vs deep lower-crust melt check");
    if (!initialized) {
        return;
    }

    auto warmLowerCrustOceanPlanet = *initialized;
    const auto& grid = *warmLowerCrustOceanPlanet.grid;
    const std::uint32_t cellCount = warmLowerCrustOceanPlanet.columnCount();
    constexpr double coolSurfaceTemperatureKelvin = 280.0;
    constexpr double thickLithosphereMeters = 40'000.0;
    constexpr double thickArcheanBasaltMeters = 21'000.0;
    constexpr double deepCrustPartialMeltTemperatureKelvin = 1380.0;
    const double deepCrustSpecificEnthalpy =
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(deepCrustPartialMeltTemperatureKelvin, 0.0, 0.0);
    const auto deepCrustState = planetColumns::invertCrustSpecificEnthalpy(deepCrustSpecificEnthalpy, 0.0, 0.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
        const double basaltMass =
            thickArcheanBasaltMeters * area * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        warmLowerCrustOceanPlanet.basaltMassKilograms[columnIndex] = basaltMass;
        warmLowerCrustOceanPlanet.felsicMassKilograms[columnIndex] = 0.0;
        warmLowerCrustOceanPlanet.surfaceIronMassKilograms[columnIndex] = 0.0;
        warmLowerCrustOceanPlanet.basaltThicknessMeters[columnIndex] = thickArcheanBasaltMeters;
        warmLowerCrustOceanPlanet.felsicThicknessMeters[columnIndex] = 0.0;
        warmLowerCrustOceanPlanet.crustInternalEnergyJoules[columnIndex] = basaltMass * deepCrustSpecificEnthalpy;
        warmLowerCrustOceanPlanet.crustTemperatureKelvin[columnIndex] = deepCrustState.temperatureKelvin;
        warmLowerCrustOceanPlanet.surfaceLiquidFraction[columnIndex] = deepCrustState.liquidFraction;
        warmLowerCrustOceanPlanet.surfaceTemperatureKelvin[columnIndex] = coolSurfaceTemperatureKelvin;
        warmLowerCrustOceanPlanet.lithosphereThicknessMeters[columnIndex] = thickLithosphereMeters;
        warmLowerCrustOceanPlanet.waterMassKilograms[columnIndex] =
            (columnIndex % 2U == 0U) ? (3'000.0 * area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter)
                                     : 0.0;
        warmLowerCrustOceanPlanet.soilRegolithMassKilograms[columnIndex] =
            (columnIndex % 2U == 1U) ? (1.0e3 * area) : 0.0;
        warmLowerCrustOceanPlanet.crustCarbonateCarbonDioxideMassKilograms[columnIndex] =
            (columnIndex % 2U == 0U) ? (1.0e3 * area) : 0.0;
        warmLowerCrustOceanPlanet.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] =
            (columnIndex % 2U == 0U) ? (5.0e2 * area) : 0.0;
        warmLowerCrustOceanPlanet.vegetationCarbonMassKilograms[columnIndex] =
            (columnIndex % 2U == 1U) ? (5.0 * area) : 0.0;
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(warmLowerCrustOceanPlanet);
    warmLowerCrustOceanPlanet.atmosphere.surfacePressurePascals = 1.0e5;
    warmLowerCrustOceanPlanet.atmosphere.nitrogenPartialPressurePascals = 8.0e4;
    warmLowerCrustOceanPlanet.atmosphere.carbonDioxidePartialPressurePascals = 2.0e4;
    warmLowerCrustOceanPlanet.atmosphere.silicateVaporPartialPressurePascals = 0.0;

    const double halfMillionYearSeconds = 5.0e5 * chronology::secondsPerJulianYear;
    std::vector<double> latitudeFactors;
    const auto coolContext = columnThermal::detail::prepareThermalColumnRadiativeInputs(
        warmLowerCrustOceanPlanet, 0.0, halfMillionYearSeconds, latitudeFactors, &workQueue);
    const auto coolSubsteps = columnThermal::detail::buildThermalSubstepForcings(
        0.0, halfMillionYearSeconds, warmLowerCrustOceanPlanet.parameters.presentSolarConstantWattsPerSquareMeter,
        coolContext.needsThinLidResolution, coolContext.hasActiveFluidLidMelt,
        coolContext.initialGreenhouseBlanketingFactor);
    requireSimulationCondition(
        failures,
        deepCrustState.liquidFraction > 0.20 && !coolContext.hasActiveFluidLidMelt &&
            !coolContext.needsThinLidResolution && coolSubsteps.size() == 1U &&
            coolContext.surfaceWindField.windEastMetersPerSecond.size() == cellCount,
        "Cool 280 K ocean world with deep lower-crust partial melt keeps hasActiveFluidLidMelt == false, runs 1 "
        "thermal substep, and keeps atmospheric/oceanic climate circulation active");

    auto thermalSingleThread = warmLowerCrustOceanPlanet;
    auto thermalMultiThread = warmLowerCrustOceanPlanet;
    const time::PhysicalInterval halfMillionYearInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(halfMillionYearSeconds)},
    };
    const auto singleOutcome = columnThermal::evolveColumnThermal(thermalSingleThread, halfMillionYearInterval);
    const auto multiOutcome =
        columnThermal::evolveColumnThermal(thermalMultiThread, halfMillionYearInterval, {}, &workQueue);
    requireSimulationCondition(failures,
                               singleOutcome.has_value() && multiOutcome.has_value() &&
                                   doubleBuffersBitwiseEqual(thermalSingleThread.surfaceTemperatureKelvin,
                                                             thermalMultiThread.surfaceTemperatureKelvin) &&
                                   doubleBuffersBitwiseEqual(thermalSingleThread.crustInternalEnergyJoules,
                                                             thermalMultiThread.crustInternalEnergyJoules) &&
                                   doubleBuffersBitwiseEqual(thermalSingleThread.mantleInternalEnergyJoules,
                                                             thermalMultiThread.mantleInternalEnergyJoules),
                               "Warm lower-crust thermal fast path preserves exact 1T == 4T bitwise parity");

    // Verify ridge differentiation enforces H_L >= H_crust and preserves surficial soil, carbonates, and vegetation on
    // a cool 280 K surface over deep warm lower crust, while still clearing surficial pools on a truly molten skin.
    auto differentiationPlanet = warmLowerCrustOceanPlanet;
    const std::uint32_t coolLandCell = 1U;
    const std::uint32_t coolOceanCell = 0U;
    const std::uint32_t moltenSurfaceCell = 3U;
    differentiationPlanet.surfaceTemperatureKelvin[moltenSurfaceCell] = 1450.0;
    const double initialLandSoil = differentiationPlanet.soilRegolithMassKilograms[coolLandCell];
    const double initialLandVegetation = differentiationPlanet.vegetationCarbonMassKilograms[coolLandCell];
    const double initialOceanCarbonate =
        differentiationPlanet.biogenicCarbonateCarbonDioxideMassKilograms[coolOceanCell];
    columnTectonics::CellDifferentiationCommitInputs ridgeCommitInputs{
        .freshRidgeFraction = 0.50,
    };
    static_cast<void>(columnTectonics::detail::commitCellDifferentiationColumnState(differentiationPlanet, coolLandCell,
                                                                                    ridgeCommitInputs, 0.0, nullptr));
    static_cast<void>(columnTectonics::detail::commitCellDifferentiationColumnState(
        differentiationPlanet, coolOceanCell, ridgeCommitInputs, 0.0, nullptr));
    static_cast<void>(columnTectonics::detail::commitCellDifferentiationColumnState(
        differentiationPlanet, moltenSurfaceCell, ridgeCommitInputs, 0.0, nullptr));
    const double coolLandTotalCrustThickness = differentiationPlanet.basaltThicknessMeters[coolLandCell] +
                                               differentiationPlanet.felsicThicknessMeters[coolLandCell];
    requireSimulationCondition(
        failures,
        differentiationPlanet.lithosphereThicknessMeters[coolLandCell] >= coolLandTotalCrustThickness - 1.0e-6 &&
            differentiationPlanet.soilRegolithMassKilograms[coolLandCell] > 0.25 * initialLandSoil &&
            differentiationPlanet.vegetationCarbonMassKilograms[coolLandCell] > 0.25 * initialLandVegetation &&
            differentiationPlanet.biogenicCarbonateCarbonDioxideMassKilograms[coolOceanCell] >
                0.25 * initialOceanCarbonate &&
            differentiationPlanet.soilRegolithMassKilograms[moltenSurfaceCell] == 0.0 &&
            differentiationPlanet.vegetationCarbonMassKilograms[moltenSurfaceCell] == 0.0,
        "Ridge crustal differentiation enforces H_L >= H_crust and preserves surficial soil/carbonates/vegetation on a "
        "cool 280 K surface while still sterilizing truly molten-skin cells");

    // Verify genuine surface-accessible magma ocean (T_surf > solidus) still activates full geometric thermal substeps
    // and suspends temperate climate circulation.
    auto surfaceMagmaPlanet = warmLowerCrustOceanPlanet;
    std::fill(surfaceMagmaPlanet.surfaceTemperatureKelvin.begin(), surfaceMagmaPlanet.surfaceTemperatureKelvin.end(),
              1500.0);
    std::fill(surfaceMagmaPlanet.lithosphereThicknessMeters.begin(),
              surfaceMagmaPlanet.lithosphereThicknessMeters.end(), 1'000.0);
    const auto magmaContext = columnThermal::detail::prepareThermalColumnRadiativeInputs(
        surfaceMagmaPlanet, 0.0, halfMillionYearSeconds, latitudeFactors, &workQueue);
    const auto magmaSubsteps = columnThermal::detail::buildThermalSubstepForcings(
        0.0, halfMillionYearSeconds, surfaceMagmaPlanet.parameters.presentSolarConstantWattsPerSquareMeter,
        magmaContext.needsThinLidResolution, magmaContext.hasActiveFluidLidMelt,
        magmaContext.initialGreenhouseBlanketingFactor);
    requireSimulationCondition(
        failures,
        magmaContext.hasActiveFluidLidMelt && magmaContext.needsThinLidResolution && magmaSubsteps.size() > 10U &&
            magmaContext.surfaceWindField.windEastMetersPerSecond.empty(),
        "Surface-accessible magma ocean (T_surf > solidus) retains full multi-substep geometric thermal ramp");
}

void checkHighMeltColumnAdaptiveSubIntegrationAndSnowCacheInvalidation(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.enableAtmosphere = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L3 Earth initializes for high-melt adaptive sub-integration and snow-cache checks");
    if (!initialized) {
        return;
    }

    // 1. High-melt Archean ridge basalt (phi ~ 0.55, T_c = 1430 K, H_L = 15 km) embedded in a warm equilibrated
    //    Archean ocean planet (phi ~ 0.25, H_L = 40 km, solid 1800 K mantle) with active 2D climate circulation:
    //    compare 1 global 0.5 Myr substep (with per-column adaptive sub-integration) against a 40-substep geometric
    //    reference and verify |dTc| < 5 K, |dTs| < 2 K, exact VerifyPlanetColumnStep conservation, and 1T == 4T parity.
    auto highMeltPlanet = *initialized;
    const auto& grid = *highMeltPlanet.grid;
    const std::uint32_t cellCount = highMeltPlanet.columnCount();
    constexpr double highMeltCrustTemperatureKelvin = 1430.0;
    constexpr double warmLowerCrustTemperatureKelvin = 1370.0;
    constexpr double solidArcheanMantleTemperatureKelvin = 1800.0;
    const double solidSpinUpEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(900.0, 0.0, 0.0);
    const auto solidSpinUpCrustState = planetColumns::invertCrustSpecificEnthalpy(solidSpinUpEnthalpy, 0.0, 0.0);
    const double highMeltSpecificEnthalpy =
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(highMeltCrustTemperatureKelvin, 0.0, 0.0);
    const auto highMeltCrustState = planetColumns::invertCrustSpecificEnthalpy(highMeltSpecificEnthalpy, 0.0, 0.0);
    const double warmLowerSpecificEnthalpy =
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(warmLowerCrustTemperatureKelvin, 0.0, 0.0);
    const auto warmLowerCrustState = planetColumns::invertCrustSpecificEnthalpy(warmLowerSpecificEnthalpy, 0.0, 0.0);
    const double solidMantleSpecificEnthalpy =
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(solidArcheanMantleTemperatureKelvin);
    const auto solidMantleState = planetColumns::invertMantleSpecificEnthalpy(solidMantleSpecificEnthalpy);
    double totalSurfaceAreaSquareMeters = 0.0;
    double totalSurfaceWaterMassKilograms = 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
        totalSurfaceAreaSquareMeters += area;
        const bool ridgeColumn = (columnIndex % 4U == 0U);
        const double basaltThicknessMeters = ridgeColumn ? 15'000.0 : 21'000.0;
        const double lithosphereThicknessMeters = ridgeColumn ? 15'000.0 : 40'000.0;
        const double basaltMass =
            basaltThicknessMeters * area * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        highMeltPlanet.basaltMassKilograms[columnIndex] = basaltMass;
        highMeltPlanet.felsicMassKilograms[columnIndex] = 0.0;
        highMeltPlanet.surfaceIronMassKilograms[columnIndex] = 0.0;
        planetColumns::seedColumnStratigraphyFromBulkScalars(highMeltPlanet, columnIndex);
        highMeltPlanet.basaltThicknessMeters[columnIndex] = basaltThicknessMeters;
        highMeltPlanet.felsicThicknessMeters[columnIndex] = 0.0;
        highMeltPlanet.crustInternalEnergyJoules[columnIndex] = basaltMass * solidSpinUpEnthalpy;
        highMeltPlanet.crustTemperatureKelvin[columnIndex] = solidSpinUpCrustState.temperatureKelvin;
        highMeltPlanet.surfaceLiquidFraction[columnIndex] = solidSpinUpCrustState.liquidFraction;
        highMeltPlanet.surfaceTemperatureKelvin[columnIndex] = 290.0;
        highMeltPlanet.lithosphereThicknessMeters[columnIndex] = lithosphereThicknessMeters;
        highMeltPlanet.mantleInternalEnergyJoules[columnIndex] =
            highMeltPlanet.mantleMassKilograms[columnIndex] * solidMantleSpecificEnthalpy;
        highMeltPlanet.mantleTemperatureKelvin[columnIndex] = solidMantleState.temperatureKelvin;
        const double columnWaterMass =
            (columnIndex % 3U != 0U) ? (3'000.0 * area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter)
                                     : 0.0;
        highMeltPlanet.waterMassKilograms[columnIndex] = columnWaterMass;
        totalSurfaceWaterMassKilograms += columnWaterMass;
        highMeltPlanet.surfaceIceMassKilograms[columnIndex] = 0.0;
        highMeltPlanet.surfaceIceFraction[columnIndex] = 0.0;
    }
    const double gravity = highMeltPlanet.parameters.surfaceGravityMetersPerSecondSquared;
    highMeltPlanet.atmosphere.atmosphericNitrogenMassKilograms = (1.0e5 * totalSurfaceAreaSquareMeters) / gravity;
    highMeltPlanet.atmosphere.atmosphericCarbonDioxideMassKilograms = (1.0e6 * totalSurfaceAreaSquareMeters) / gravity;
    highMeltPlanet.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    highMeltPlanet.atmosphere.atmosphericOxygenMassKilograms = 0.0;
    highMeltPlanet.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
    highMeltPlanet.atmosphere.condensedSurfaceWaterMassKilograms = totalSurfaceWaterMassKilograms;
    columnAtmosphere::refreshHydrostaticAtmosphereState(highMeltPlanet.atmosphere, gravity,
                                                        totalSurfaceAreaSquareMeters, 290.0);
    highMeltPlanet.core.temperatureKelvin = 3800.0;
    highMeltPlanet.core.internalEnergyJoules = highMeltPlanet.core.massKilograms *
                                               highMeltPlanet.core.specificHeatCapacityJoulesPerKilogramKelvin *
                                               highMeltPlanet.core.temperatureKelvin;

    const std::int64_t halfMillionYearWholeSeconds =
        static_cast<std::int64_t>(5.0e5 * chronology::secondsPerJulianYear);
    const time::PhysicalInterval halfMillionYearInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{halfMillionYearWholeSeconds},
    };
    // Spin up surface radiative-climate equilibrium before emplacing hot Archean ridge basalt into the crust.
    bool spinUpSucceeded = true;
    for (int spinUpStep = 0; spinUpStep < 3; ++spinUpStep) {
        if (!columnThermal::evolveColumnThermal(highMeltPlanet, halfMillionYearInterval, {}, &workQueue).has_value()) {
            spinUpSucceeded = false;
            break;
        }
    }
    requireSimulationCondition(failures, spinUpSucceeded,
                               "High-melt Archean ocean fixture reaches surface radiative-climate equilibrium");
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const bool ridgeColumn = (columnIndex % 4U == 0U);
        highMeltPlanet.lithosphereThicknessMeters[columnIndex] = ridgeColumn ? 15'000.0 : 40'000.0;
        highMeltPlanet.crustInternalEnergyJoules[columnIndex] =
            highMeltPlanet.basaltMassKilograms[columnIndex] *
            (ridgeColumn ? highMeltSpecificEnthalpy : warmLowerSpecificEnthalpy);
        highMeltPlanet.crustTemperatureKelvin[columnIndex] =
            ridgeColumn ? highMeltCrustState.temperatureKelvin : warmLowerCrustState.temperatureKelvin;
        highMeltPlanet.surfaceLiquidFraction[columnIndex] =
            ridgeColumn ? highMeltCrustState.liquidFraction : warmLowerCrustState.liquidFraction;
    }
    std::vector<double> latitudeFactors;
    const auto highMeltContext = columnThermal::detail::prepareThermalColumnRadiativeInputs(
        highMeltPlanet, 0.0, static_cast<double>(halfMillionYearWholeSeconds), latitudeFactors, &workQueue);
    const auto highMeltSubsteps = columnThermal::detail::buildThermalSubstepForcings(
        0.0, static_cast<double>(halfMillionYearWholeSeconds),
        highMeltPlanet.parameters.presentSolarConstantWattsPerSquareMeter, highMeltContext.needsThinLidResolution,
        highMeltContext.hasActiveFluidLidMelt, highMeltContext.initialGreenhouseBlanketingFactor);

    const auto initialBalance = planetColumns::computePlanetColumnBalance(highMeltPlanet, &workQueue);
    auto singleSubstepSingleThread = highMeltPlanet;
    auto singleSubstepMultiThread = highMeltPlanet;
    const auto singleOutcome = columnThermal::evolveColumnThermal(singleSubstepSingleThread, halfMillionYearInterval);
    const auto multiOutcome =
        columnThermal::evolveColumnThermal(singleSubstepMultiThread, halfMillionYearInterval, {}, &workQueue);
    const auto verifiedBalance =
        planetColumns::verifyPlanetColumnStepFromBalance(initialBalance, singleSubstepMultiThread, &workQueue);

    // Resolved 40-substep geometric reference spanning the exact same 0.5 Myr interval.
    auto referencePlanet = highMeltPlanet;
    constexpr std::uint32_t referenceSubstepCount = 40U;
    constexpr double geometricGrowthRatio = 1.24;
    double weightSum = 0.0;
    double weightTerm = 1.0;
    for (std::uint32_t stepIndex = 0U; stepIndex < referenceSubstepCount; ++stepIndex) {
        weightSum += weightTerm;
        weightTerm *= geometricGrowthRatio;
    }
    std::int64_t elapsedWholeSeconds = 0;
    weightTerm = 1.0;
    bool referenceSucceeded = true;
    for (std::uint32_t stepIndex = 0U; stepIndex < referenceSubstepCount; ++stepIndex) {
        const std::int64_t remainingWholeSeconds = halfMillionYearWholeSeconds - elapsedWholeSeconds;
        const std::int64_t stepWholeSeconds =
            (stepIndex + 1U == referenceSubstepCount)
                ? remainingWholeSeconds
                : std::clamp(static_cast<std::int64_t>(std::llround(static_cast<double>(halfMillionYearWholeSeconds) *
                                                                    (weightTerm / weightSum))),
                             std::int64_t{1}, remainingWholeSeconds);
        const time::PhysicalInterval subInterval{
            .beginSeconds = time::ExactSeconds{elapsedWholeSeconds},
            .durationSeconds = time::ExactSeconds{stepWholeSeconds},
        };
        if (!columnThermal::evolveColumnThermal(referencePlanet, subInterval, {}, &workQueue).has_value()) {
            referenceSucceeded = false;
            break;
        }
        elapsedWholeSeconds += stepWholeSeconds;
        weightTerm *= geometricGrowthRatio;
    }

    double maximumCrustTemperatureDifferenceKelvin = 0.0;
    double maximumSurfaceTemperatureDifferenceKelvin = 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        maximumCrustTemperatureDifferenceKelvin =
            std::max(maximumCrustTemperatureDifferenceKelvin,
                     std::abs(singleSubstepMultiThread.crustTemperatureKelvin[columnIndex] -
                              referencePlanet.crustTemperatureKelvin[columnIndex]));
        maximumSurfaceTemperatureDifferenceKelvin =
            std::max(maximumSurfaceTemperatureDifferenceKelvin,
                     std::abs(singleSubstepMultiThread.surfaceTemperatureKelvin[columnIndex] -
                              referencePlanet.surfaceTemperatureKelvin[columnIndex]));
    }
    const bool highMeltBitwiseParity = doubleBuffersBitwiseEqual(singleSubstepSingleThread.crustTemperatureKelvin,
                                                                 singleSubstepMultiThread.crustTemperatureKelvin) &&
                                       doubleBuffersBitwiseEqual(singleSubstepSingleThread.surfaceTemperatureKelvin,
                                                                 singleSubstepMultiThread.surfaceTemperatureKelvin) &&
                                       doubleBuffersBitwiseEqual(singleSubstepSingleThread.crustInternalEnergyJoules,
                                                                 singleSubstepMultiThread.crustInternalEnergyJoules) &&
                                       doubleBuffersBitwiseEqual(singleSubstepSingleThread.mantleInternalEnergyJoules,
                                                                 singleSubstepMultiThread.mantleInternalEnergyJoules);
    if (currentTest.verbose) {
        std::printf("  [columnThermal-phi055-ode] phi=%.3f globalSubsteps=%zu max|dTc|=%.3f K max|dTs|=%.3f K "
                    "Tc0=%.1f->%.1f K (ref %.1f K) parity=%d\n",
                    highMeltCrustState.liquidFraction, highMeltSubsteps.size(), maximumCrustTemperatureDifferenceKelvin,
                    maximumSurfaceTemperatureDifferenceKelvin, highMeltCrustState.temperatureKelvin,
                    singleSubstepMultiThread.crustTemperatureKelvin[0], referencePlanet.crustTemperatureKelvin[0],
                    highMeltBitwiseParity ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        highMeltCrustState.liquidFraction > 0.50 && highMeltSubsteps.size() == 1U && singleOutcome.has_value() &&
            multiOutcome.has_value() && referenceSucceeded && verifiedBalance.has_value() &&
            maximumCrustTemperatureDifferenceKelvin < 5.0 && maximumSurfaceTemperatureDifferenceKelvin < 2.0 &&
            highMeltBitwiseParity,
        "High-melt phi ~ 0.55 ridge column on a 0.5 Myr single global substep matches 40-substep geometric reference "
        "(|dTc| < 5 K, |dTs| < 2 K), closes VerifyPlanetColumnStep conservation, and preserves 1T == 4T parity");

    // 2. Cold-pole -> hot-surface substep transition must invalidate cached polar snow cover immediately so stale
    //    high-albedo snow never leaks onto hot snow-free land across surfaceHotAndSnowFree.
    auto snowTransitionPlanet = highMeltPlanet;
    const double solidCoolCrustEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(290.0, 0.0, 0.0);
    const auto solidCoolCrustState = planetColumns::invertCrustSpecificEnthalpy(solidCoolCrustEnthalpy, 0.0, 0.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const double absLatitude = std::abs(grid.cellDirections[columnIndex].coordinateY);
        const bool isPolarLand = absLatitude > 0.65;
        snowTransitionPlanet.surfaceTemperatureKelvin[columnIndex] = isPolarLand ? 255.0 : 285.0;
        snowTransitionPlanet.waterMassKilograms[columnIndex] =
            isPolarLand ? 0.0
                        : (3'000.0 * std::max(grid.cellAreasSquareMeters[columnIndex], 1.0) *
                           planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
        snowTransitionPlanet.crustInternalEnergyJoules[columnIndex] =
            snowTransitionPlanet.basaltMassKilograms[columnIndex] * solidCoolCrustEnthalpy;
        snowTransitionPlanet.crustTemperatureKelvin[columnIndex] = solidCoolCrustState.temperatureKelvin;
        snowTransitionPlanet.surfaceLiquidFraction[columnIndex] = solidCoolCrustState.liquidFraction;
    }
    snowTransitionPlanet.atmosphere.surfacePressurePascals = 1.0e5;
    snowTransitionPlanet.atmosphere.nitrogenPartialPressurePascals = 9.9e4;
    snowTransitionPlanet.atmosphere.carbonDioxidePartialPressurePascals = 1.0e3;
    std::vector<double> snowLatitudeFactors;
    const double shortSubstepSeconds = 10.0 * chronology::secondsPerJulianYear;
    auto snowContext = columnThermal::detail::prepareThermalColumnRadiativeInputs(
        snowTransitionPlanet, 0.0, shortSubstepSeconds, snowLatitudeFactors, &workQueue);
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<columnThermal::ColumnThermalTotals> chunkTotals(chunkCount);
    const auto firstSubstepForcing = columnThermal::detail::buildSingleThermalSubstepForcing(
        0.0, shortSubstepSeconds, snowTransitionPlanet.parameters.presentSolarConstantWattsPerSquareMeter);
    const auto coldSubstepResult = columnThermal::detail::advanceThermalColumnSubstep(
        snowTransitionPlanet, snowContext, firstSubstepForcing, snowLatitudeFactors, chunkSize, chunkTotals.span(), {},
        &workQueue);
    double maximumCachedColdSnow = 0.0;
    for (const double snowFraction : snowContext.cachedLateralForcing.terrestrialSnowCoverFraction) {
        maximumCachedColdSnow = std::max(maximumCachedColdSnow, snowFraction);
    }

    // Warm the entire planet above the surfaceHotAndSnowFree gate (meanT > 380 K, minT > 300 K) before substep 1.
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        snowTransitionPlanet.surfaceTemperatureKelvin[columnIndex] = 390.0;
    }
    snowContext.currentMeanSurfaceTemperatureKelvin = 390.0;
    snowContext.currentMinimumSurfaceTemperatureKelvin = 390.0;
    const auto secondSubstepForcing = columnThermal::detail::buildSingleThermalSubstepForcing(
        shortSubstepSeconds, shortSubstepSeconds,
        snowTransitionPlanet.parameters.presentSolarConstantWattsPerSquareMeter);
    const auto hotSubstepResult = columnThermal::detail::advanceThermalColumnSubstep(
        snowTransitionPlanet, snowContext, secondSubstepForcing, snowLatitudeFactors, chunkSize, chunkTotals.span(), {},
        &workQueue);
    double maximumCachedHotSnow = 0.0;
    for (const double snowFraction : snowContext.cachedLateralForcing.terrestrialSnowCoverFraction) {
        maximumCachedHotSnow = std::max(maximumCachedHotSnow, snowFraction);
    }
    requireSimulationCondition(
        failures,
        coldSubstepResult.has_value() && hotSubstepResult.has_value() && maximumCachedColdSnow > 0.5 &&
            !snowContext.cachedLateralHasAnySnowCover && maximumCachedHotSnow == 0.0,
        "Cold-pole to hot-surface thermal substep transition immediately invalidates cached polar snow cover");

    // 3. Shared surface-accessible melt gate across EvaluatePlanetCoolingRegime & computeColumnSolidCrustCompetence:
    //    a cool 290 K, 30 km lid with bulk lower-crust phi = 0.45 must stay in solid-lid mode with competence == 1.0,
    //    whereas a genuine thin or hot molten lid (H_L = 2 km, phi = 0.45 or T_surf = 1400 K) activates subwindowing.
    auto coolingRegimePlanet = highMeltPlanet;
    const double bulkPartialMeltEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(1410.0, 0.0, 0.0);
    const auto bulkPartialMeltState = planetColumns::invertCrustSpecificEnthalpy(bulkPartialMeltEnthalpy, 0.0, 0.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        coolingRegimePlanet.surfaceTemperatureKelvin[columnIndex] = 290.0;
        coolingRegimePlanet.lithosphereThicknessMeters[columnIndex] = 30'000.0;
        coolingRegimePlanet.crustInternalEnergyJoules[columnIndex] =
            coolingRegimePlanet.basaltMassKilograms[columnIndex] * bulkPartialMeltEnthalpy;
        coolingRegimePlanet.crustTemperatureKelvin[columnIndex] = bulkPartialMeltState.temperatureKelvin;
        coolingRegimePlanet.surfaceLiquidFraction[columnIndex] = bulkPartialMeltState.liquidFraction;
    }
    const time::PhysicalInterval oneMillionYearStep{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    const bool coolDeepMeltSolidMode =
        bulkPartialMeltState.liquidFraction > planetColumns::crustMeltPercolationThreshold &&
        !planetEvolution::detail::hasActiveFluidLidSolidification(coolingRegimePlanet) &&
        !planetEvolution::detail::requiresThinLithosphereSubwindowing(coolingRegimePlanet) &&
        !planetEvolution::detail::shouldUseSubwindowedThermalBolidePath(coolingRegimePlanet, oneMillionYearStep,
                                                                        true) &&
        columnImpacts::computeColumnSolidCrustCompetence(coolingRegimePlanet, 0U) == 1.0;

    auto thinMoltenLidPlanet = coolingRegimePlanet;
    std::fill(thinMoltenLidPlanet.lithosphereThicknessMeters.begin(),
              thinMoltenLidPlanet.lithosphereThicknessMeters.end(), 2'000.0);
    const bool thinMoltenLidSubwindowed =
        planetEvolution::detail::hasActiveFluidLidSolidification(thinMoltenLidPlanet) &&
        planetEvolution::detail::requiresThinLithosphereSubwindowing(thinMoltenLidPlanet) &&
        planetEvolution::detail::shouldUseSubwindowedThermalBolidePath(thinMoltenLidPlanet, oneMillionYearStep, true) &&
        columnImpacts::computeColumnSolidCrustCompetence(thinMoltenLidPlanet, 0U) < 0.99;
    requireSimulationCondition(
        failures, coolDeepMeltSolidMode && thinMoltenLidSubwindowed,
        "Shared surface-accessible melt gate keeps cool 290 K 30 km lid with phi = 0.45 in solid-lid mode "
        "(competence == 1.0) while thin/hot molten lids still activate subwindowing and fluid-lid competence");

    // 4. Direct adaptive 2-node sub-integration exact compensated lateral & solar energy closure (< 1e-14).
    const double testAreaSquareMeters = std::max(grid.cellAreasSquareMeters[0], 1.0);
    const double testDurationSeconds = 5.0e5 * chronology::secondsPerJulianYear;
    const double testBasaltMassKilograms =
        15'000.0 * testAreaSquareMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double testMantleMassKilograms = highMeltPlanet.mantleMassKilograms[0];
    const double initialCrustEnergyJoules = testBasaltMassKilograms * highMeltSpecificEnthalpy;
    const double initialMantleEnergyJoules = testMantleMassKilograms * solidMantleSpecificEnthalpy;
    const columnThermal::ImplicitTwoNodeParameters adaptiveParameters{
        .areaSquareMeters = testAreaSquareMeters,
        .coreBoundaryAreaSquareMeters = 0.25 * testAreaSquareMeters,
        .coreBoundaryLayerThicknessMeters = 100'000.0,
        .durationSeconds = testDurationSeconds,
        .mantleMassKilograms = testMantleMassKilograms,
        .crustMassKilograms = testBasaltMassKilograms,
        .felsicMassFraction = 0.0,
        .ironMassFraction = 0.0,
        .crustThicknessMeters = 15'000.0,
        .lithosphereThicknessMeters = 15'000.0,
        .crustConductivityWattsPerMeterKelvin = 2.5,
        .emissivity = 0.94,
        .effectiveRadiativeEmissivity = 0.20,
        .absorbedSolarFluxWattsPerSquareMeter = 220.0,
        .lateralHeatFluxWattsPerSquareMeter = -47.5,
        .coreTemperatureKelvin = 3800.0,
        .surfaceGravityMetersPerSecondSquared = 9.81,
        .mantleDepthMeters = 2.89e6,
        .mantleRadiogenicEnergyJoules = 1.0e20,
        .crustRadiogenicEnergyJoules = 2.0e19,
    };
    const auto adaptiveSolved = columnThermal::solveImplicitTwoNodeThermalStep(
        initialMantleEnergyJoules, initialCrustEnergyJoules, highMeltCrustState.liquidFraction, adaptiveParameters);
    const double expectedSolarEnergyJoules =
        adaptiveParameters.absorbedSolarFluxWattsPerSquareMeter * testAreaSquareMeters * testDurationSeconds;
    const double expectedLateralEnergyJoules =
        adaptiveParameters.lateralHeatFluxWattsPerSquareMeter * testAreaSquareMeters * testDurationSeconds;
    const double solarRelativeError =
        std::abs(adaptiveSolved.solarEnergyJoules - expectedSolarEnergyJoules) / expectedSolarEnergyJoules;
    const double lateralRelativeError = std::abs(adaptiveSolved.lateralHeatEnergyJoules - expectedLateralEnergyJoules) /
                                        std::abs(expectedLateralEnergyJoules);
    const double totalEnergyClosureResidual =
        std::abs((adaptiveSolved.crustEnergyJoules + adaptiveSolved.mantleEnergyJoules) -
                 (initialCrustEnergyJoules + initialMantleEnergyJoules) -
                 (adaptiveParameters.crustRadiogenicEnergyJoules + adaptiveParameters.mantleRadiogenicEnergyJoules +
                  adaptiveSolved.coreHeatExtractedJoules + adaptiveSolved.solarEnergyJoules +
                  adaptiveSolved.lateralHeatEnergyJoules - adaptiveSolved.radiatedEnergyJoules));
    const double relativeEnergyClosureError =
        totalEnergyClosureResidual / (initialCrustEnergyJoules + initialMantleEnergyJoules);
    requireSimulationCondition(
        failures,
        solarRelativeError < 1.0e-14 && lateralRelativeError < 1.0e-14 && relativeEnergyClosureError < 1.0e-14,
        "Adaptive per-column thermal sub-integration closes solar, zero-sum lateral, and total 2-node energy to < "
        "1e-14");
}

void checkEarlyMagmaOceanConservationAndBitwiseParity(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Seed 42 L3 initializes for early magma-ocean 1 Myr conservation & parity check");
    if (!initialized) {
        return;
    }

    const time::PhysicalInterval oneMillionYearInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto singleThread = planetEvolution::advancePlanetColumns(*initialized, oneMillionYearInterval);
    const planetEvolution::PlanetStepInputs multiThreadInputs{.workQueue = &workQueue};
    const auto multiThread =
        planetEvolution::advancePlanetColumns(*initialized, oneMillionYearInterval, multiThreadInputs);
    requireSimulationCondition(failures, singleThread.has_value() && multiThread.has_value(),
                               "Seed 42 L3 0 -> 1 Myr magma-ocean cooling succeeds and passes balance checks on 1T/4T");
    if (!singleThread || !multiThread) {
        return;
    }

    const auto& left = singleThread->columns;
    const auto& right = multiThread->columns;
    const bool bitwiseParity =
        doubleBuffersBitwiseEqual(left.mantleTemperatureKelvin, right.mantleTemperatureKelvin) &&
        doubleBuffersBitwiseEqual(left.surfaceTemperatureKelvin, right.surfaceTemperatureKelvin) &&
        doubleBuffersBitwiseEqual(left.mantleInternalEnergyJoules, right.mantleInternalEnergyJoules) &&
        doubleBuffersBitwiseEqual(left.crustInternalEnergyJoules, right.crustInternalEnergyJoules) &&
        doubleBuffersBitwiseEqual(left.surfaceHeatFluxWattsPerSquareMeter, right.surfaceHeatFluxWattsPerSquareMeter);
    const auto summary = summarizePolarThermalAndContinentState(left);
    if (currentTest.verbose) {
        std::printf("  [columnThermal-1Myr L3 Seed 42] dTm(P-E)=%+.3f K bitwise=%d\n",
                    summary.polarMinusEquatorialMantleKelvin, bitwiseParity ? 1 : 0);
    }
    requireSimulationCondition(
        failures, bitwiseParity && std::abs(summary.polarMinusEquatorialMantleKelvin) < 2.0,
        "Seed 42 L3 at 1 Myr eliminates the -8 K polar mantle imprint (|dTm| < 2 K) with exact 1T == 4T parity");
}

void checkMultiSeedEarlyEvolutionEliminatesPolarContinentLockIn(int& failures, core::WorkQueue& workQueue) {
    constexpr double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const planetEvolution::PlanetStepInputs multiThreadInputs{.workQueue = &workQueue};

    for (const std::uint64_t seed : {std::uint64_t{42U}, std::uint64_t{137U}}) {
        planetColumns::PlanetParameters parameters{};
        parameters.seed = seed;
        parameters.subdivisionLevel = 4U;
        auto initialized = planetEvolution::initializePlanetColumns(parameters);
        requireSimulationCondition(failures, initialized.has_value(),
                                   "L4 multi-seed fixture initializes for 0 -> 500 Myr polar bias check");
        if (!initialized) {
            return;
        }
        auto state = std::move(*initialized);

        // Verify exact 1T == 4T bitwise parity across the initial 0 -> 1 Myr magma-ocean solidification step on Seed
        // 42 L4 (multi-chunk).
        const time::PhysicalInterval firstMillionYear{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(secondsPerMillionYears)},
        };
        auto stepOneMulti = planetEvolution::advancePlanetColumns(state, firstMillionYear, multiThreadInputs);
        requireSimulationCondition(failures, stepOneMulti.has_value(), "L4 0 -> 1 Myr magma-ocean step succeeds on 4T");
        if (!stepOneMulti) {
            return;
        }
        if (seed == 42U) {
            auto stepOneSingle = planetEvolution::advancePlanetColumns(state, firstMillionYear);
            requireSimulationCondition(failures, stepOneSingle.has_value(),
                                       "L4 Seed 42 0 -> 1 Myr magma-ocean step succeeds on 1T");
            if (stepOneSingle) {
                const bool levelFourBitwiseParity =
                    doubleBuffersBitwiseEqual(stepOneSingle->columns.mantleTemperatureKelvin,
                                              stepOneMulti->columns.mantleTemperatureKelvin) &&
                    doubleBuffersBitwiseEqual(stepOneSingle->columns.surfaceTemperatureKelvin,
                                              stepOneMulti->columns.surfaceTemperatureKelvin) &&
                    doubleBuffersBitwiseEqual(stepOneSingle->columns.mantleInternalEnergyJoules,
                                              stepOneMulti->columns.mantleInternalEnergyJoules);
                requireSimulationCondition(failures, levelFourBitwiseParity,
                                           "L4 Seed 42 0 -> 1 Myr magma-ocean step preserves exact 1T == 4T parity");
            }
        }
        state = std::move(stepOneMulti->columns);

        const auto summaryOneMillionYears = summarizePolarThermalAndContinentState(state);
        double elapsedMillionYears = 1.0;
        const auto advanceToTargetMillionYears = [&](double targetMillionYears) -> bool {
            while (elapsedMillionYears + 1.0e-9 < targetMillionYears) {
                const double maximumStep =
                    elapsedMillionYears < 10.0 ? 3.0 : (elapsedMillionYears < 100.0 ? 15.0 : 50.0);
                const double stepMillionYears = std::min(targetMillionYears - elapsedMillionYears, maximumStep);
                const time::PhysicalInterval interval{
                    .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                        std::llround(elapsedMillionYears * secondsPerMillionYears))},
                    .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                        std::llround(stepMillionYears * secondsPerMillionYears))},
                };
                auto next = planetEvolution::advancePlanetColumns(state, interval, multiThreadInputs);
                if (!next) {
                    return false;
                }
                state = std::move(next->columns);
                elapsedMillionYears += stepMillionYears;
            }
            return true;
        };

        const bool reachedOneHundred = advanceToTargetMillionYears(100.0);
        requireSimulationCondition(failures, reachedOneHundred, "L4 seed advances cleanly to 100 Myr");
        if (!reachedOneHundred) {
            return;
        }
        const auto summaryOneHundredMillionYears = summarizePolarThermalAndContinentState(state);

        const bool reachedFiveHundred = advanceToTargetMillionYears(500.0);
        requireSimulationCondition(failures, reachedFiveHundred, "L4 seed advances cleanly to 500 Myr");
        if (!reachedFiveHundred) {
            return;
        }
        const auto summaryFiveHundredMillionYears = summarizePolarThermalAndContinentState(state);

        if (currentTest.verbose) {
            std::printf("  [columnThermal-integration L4 Seed %llu] dTm(1Myr)=%+.2f K dTm(100Myr)=%+.2f K "
                        "proto(500Myr)=%.2f%% M_f=%.2e kg P_sh45=%.1f%% P2_f=%+.2f\n",
                        static_cast<unsigned long long>(seed), summaryOneMillionYears.polarMinusEquatorialMantleKelvin,
                        summaryOneHundredMillionYears.polarMinusEquatorialMantleKelvin,
                        100.0 * summaryFiveHundredMillionYears.protoContinentAreaFraction,
                        summaryFiveHundredMillionYears.totalFelsicMassKilograms,
                        100.0 * summaryFiveHundredMillionYears.polarFelsicMassShareAboveFortyFiveDegrees,
                        summaryFiveHundredMillionYears.felsicMassSecondLegendre);
        }

        // At 500 Myr (~4.07 Ga Hadean/Eoarchean boundary), Stolper 3.5 GPa lid-limited plume TTG has nucleated juvenile
        // proto-cratons (M_f > 1e18 kg) without runaway Hadean thickening, and both the mantle thermal field and
        // emerging felsic mass distribution must remain free of the old polar lock-in bias.
        requireSimulationCondition(
            failures,
            std::abs(summaryOneMillionYears.polarMinusEquatorialMantleKelvin) < 2.0 &&
                summaryOneHundredMillionYears.polarMinusEquatorialMantleKelvin > -5.0 &&
                summaryFiveHundredMillionYears.totalFelsicMassKilograms > 1.0e18 &&
                summaryFiveHundredMillionYears.polarFelsicMassShareAboveFortyFiveDegrees < 0.50 &&
                summaryFiveHundredMillionYears.felsicMassSecondLegendre < 0.25,
            "L4 early 0 -> 500 Myr evolution eliminates the -8 K -> -29 K polar mantle imprint and prevents polar "
            "continent lock-in (P2 follows random seed rather than locking near +0.90)");
    }
}

} // namespace

int runColumnThermalCoreTests() {
    int failures = 0;
    core::WorkQueue workQueue(4U);
    checkMagmaOceanRedistributionLawsAndZeroSumConservation(failures, workQueue);
    checkSolidAirlessPartialMeltAndUniformBounds(failures, workQueue);
    checkSurfaceAccessibleFluidLidAndWarmLowerCrustFastPath(failures, workQueue);
    checkHighMeltColumnAdaptiveSubIntegrationAndSnowCacheInvalidation(failures, workQueue);
    checkEarlyMagmaOceanConservationAndBitwiseParity(failures, workQueue);
    return failures;
}

int runColumnThermalIntegrationTests() {
    int failures = 0;
    core::WorkQueue workQueue(4U);
    checkMultiSeedEarlyEvolutionEliminatesPolarContinentLockIn(failures, workQueue);
    return failures;
}

} // namespace derivean::simulation::test
