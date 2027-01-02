// Cohesive #578/#596 geodynamics calibration unit test suite (498 lines): verifies primordial post-quench equilibrium,
// smooth Moho eclogitization/recycling, total-crust ceilings, hydrostatic continental support, water retention,
// stratigraphy scalar-vs-tiled bitwise parity, and convergent mantle advection headroom conservation.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/DeepMantleWaterStorageCapacity.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"
#include "column-tectonics/constant/ColumnTectonicsMagmatismConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"
#include "column-tectonics/fn/OverridingCrustArcDifferentiation.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkPrimordialEquilibriumAndCoreSuperheat(int& failures) {
    planetColumns::PlanetParameters hotParameters{};
    hotParameters.seed = 42U;
    hotParameters.subdivisionLevel = 2U;
    auto hotPlanet = planetEvolution::initializePlanetColumns(hotParameters);
    requireSimulationCondition(failures, hotPlanet.has_value(), "Hot Hadean planet initializes");
    if (!hotPlanet) {
        return;
    }
    const double mantleDepth =
        std::max(hotPlanet->parameters.referenceRadiusMeters - hotPlanet->core.radiusMeters, 0.0);
    const double lockupTemperature = planetColumns::computeMantleRheologicalLockupTemperatureKelvin();
    const double expectedAdiabat =
        lockupTemperature +
        planetColumns::computeMantleAdiabaticTemperatureRiseKelvin(
            lockupTemperature, hotPlanet->parameters.surfaceGravityMetersPerSecondSquared, mantleDepth);
    requireSimulationCondition(
        failures, hotPlanet->basaltThicknessMeters[0U] >= 24'000.0 && hotPlanet->basaltThicknessMeters[0U] <= 25'500.0,
        "Hot Hadean initialization seeds ~25 km decompression-equilibrium primordial basalt");
    requireSimulationNear(failures, "Post-quench core-mantle boundary superheat matches physical 480 K anchor",
                          hotPlanet->core.temperatureKelvin - expectedAdiabat,
                          planetColumns::initialCoreSuperheatAboveLowerMantleKelvin, 25.0, "K");

    planetColumns::PlanetParameters coolParameters = hotParameters;
    coolParameters.initialPotentialTemperatureKelvin = 1550.0;
    auto coolPlanet = planetEvolution::initializePlanetColumns(coolParameters);
    requireSimulationCondition(failures, coolPlanet.has_value(), "Cool modern planet initializes");
    if (coolPlanet) {
        requireSimulationNear(failures, "Cool 1550 K planet preserves 7 km primordial oceanic basalt",
                              coolPlanet->basaltThicknessMeters[0U],
                              planetColumns::initialPrimordialBasaltThicknessMeters, 150.0, "m");
    }
}

void checkSmoothMohoEclogitizationAndRecycling(int& failures) {
    constexpr double gravity = 9.81;
    const double thinBelowSeven =
        columnTectonics::computeMaficEclogitizationFraction(6'990.0, 0.0, 6'990.0, 60'000.0, gravity);
    const double thinAboveSeven =
        columnTectonics::computeMaficEclogitizationFraction(7'010.0, 0.0, 7'010.0, 60'000.0, gravity);
    requireSimulationNear(failures, "Eclogitization fraction has zero 7 km discontinuity cliff", thinAboveSeven,
                          thinBelowSeven, 0.01, "");
    const double shallowPlateau =
        columnTectonics::computeMaficEclogitizationFraction(25'000.0, 0.0, 25'000.0, 25'000.0, gravity);
    const double deepPlateau =
        columnTectonics::computeMaficEclogitizationFraction(52'000.0, 0.0, 52'000.0, 52'000.0, gravity);
    const double ultraDeepPlateau =
        columnTectonics::computeMaficEclogitizationFraction(70'000.0, 0.0, 70'000.0, 70'000.0, gravity);
    requireSimulationCondition(failures,
                               shallowPlateau == 0.0 && deepPlateau > 0.01 && ultraDeepPlateau > 0.15 &&
                                   ultraDeepPlateau > deepPlateau,
                               "In-situ Moho eclogitization activates smoothly across 1.30-1.85 GPa without 7 km cap");

    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 2U;
    auto planet = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, planet.has_value(), "Recycling test planet initializes");
    if (!planet) {
        return;
    }
    const double area = planet->grid->cellAreasSquareMeters[0U];
    planet->basaltThicknessMeters[0U] = 35'000.0;
    planet->basaltMassKilograms[0U] = 35'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
    planet->felsicThicknessMeters[0U] = 0.0;
    planet->felsicMassKilograms[0U] = 0.0;
    planet->lithosphereThicknessMeters[0U] = 85'000.0;
    planet->mantleTemperatureKelvin[0U] = 1880.0;
    planet->surfaceTemperatureKelvin[0U] = 288.0;
    planet->brittleDamage[0U] = 0.85;
    planetColumns::seedColumnStratigraphyFromBulkScalars(*planet, 0U);

    columnTectonics::CrustalDifferentiationParameters differentiationParameters{};
    differentiationParameters.meanMantleTemperatureKelvin = 1880.0;
    differentiationParameters.ambientReferenceMantleTemperatureKelvin = 1880.0;
    differentiationParameters.ridgeRateFactor = 0.5;
    differentiationParameters.decompressionMeltRateFactor = 0.5;
    differentiationParameters.subductionRateFactor = 0.5;
    differentiationParameters.surfaceGravityMetersPerSecondSquared =
        planet->parameters.surfaceGravityMetersPerSecondSquared;
    columnTectonics::CrustalDifferentiationWorkspace workspace{};
    workspace.resize(planet->columnCount(), 1U);

    planet->slabPullLoadKilogramsPerSquareMeter[0U] = 0.0;
    columnTectonics::CellDifferentiationDelta deltaAtZero{};
    columnTectonics::detail::evaluateCellRidgeAndDecompressionMagmatism(*planet, 0U, differentiationParameters,
                                                                        workspace, deltaAtZero);
    planet->slabPullLoadKilogramsPerSquareMeter[0U] = 100.0;
    columnTectonics::CellDifferentiationDelta deltaAtTiny{};
    columnTectonics::detail::evaluateCellRidgeAndDecompressionMagmatism(*planet, 0U, differentiationParameters,
                                                                        workspace, deltaAtTiny);
    requireSimulationNear(failures, "Recycling threshold has zero step cliff at slabPullLoad = 0+",
                          deltaAtTiny.effectiveRecyclingThresholdMeters, deltaAtZero.effectiveRecyclingThresholdMeters,
                          10.0, "m");

    // Verify C^0 continuity across decompressionExcessMeters: 0 -> +epsilon on a damaged subducting hot-Archean column
    // (T_ambient = 1760 K so the mantle is sub-fertility-saturated and genuinely crosses decompressionExcess > 0 at +25
    // K).
    planet->lithosphereThicknessMeters[0U] = 55'000.0;
    planet->slabPullLoadKilogramsPerSquareMeter[0U] = 5.0e5;
    differentiationParameters.meanMantleTemperatureKelvin = 1760.0;
    differentiationParameters.ambientReferenceMantleTemperatureKelvin = 1760.0;
    planet->mantleTemperatureKelvin[0U] = 1760.0 + 24.99;
    columnTectonics::CellDifferentiationDelta deltaBelowDecompression{};
    columnTectonics::detail::evaluateCellRidgeAndDecompressionMagmatism(*planet, 0U, differentiationParameters,
                                                                        workspace, deltaBelowDecompression);
    planet->mantleTemperatureKelvin[0U] = 1760.0 + 25.05;
    columnTectonics::CellDifferentiationDelta deltaAboveDecompression{};
    columnTectonics::detail::evaluateCellRidgeAndDecompressionMagmatism(*planet, 0U, differentiationParameters,
                                                                        workspace, deltaAboveDecompression);
    requireSimulationCondition(failures,
                               deltaAboveDecompression.effectiveRecyclingThresholdMeters >
                                   deltaBelowDecompression.effectiveRecyclingThresholdMeters,
                               "Damaged Archean column crosses decompressionExcess > 0 at T_m = T_ambient + 25.05 K");
    requireSimulationNear(failures, "Recycling threshold has zero 9->25 km jump at decompressionExcess = 0+",
                          deltaAboveDecompression.effectiveRecyclingThresholdMeters,
                          deltaBelowDecompression.effectiveRecyclingThresholdMeters, 50.0, "m");
    planet->lithosphereThicknessMeters[0U] = 85'000.0;

    // Verify thick mature continents (felsic >= 35 km, cap == 0) never collapse their base recycling threshold to 0.
    planet->basaltThicknessMeters[0U] = 8'000.0;
    planet->basaltMassKilograms[0U] = 8'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
    planet->felsicThicknessMeters[0U] = 35'000.0;
    planet->felsicMassKilograms[0U] = 35'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area;
    planet->mantleTemperatureKelvin[0U] = 1650.0;
    planet->slabPullLoadKilogramsPerSquareMeter[0U] = 0.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(*planet, 0U);
    differentiationParameters.meanMantleTemperatureKelvin = 1650.0;
    differentiationParameters.ambientReferenceMantleTemperatureKelvin = 1650.0;
    columnTectonics::CellDifferentiationDelta deltaContinent{};
    columnTectonics::detail::evaluateCellRidgeAndDecompressionMagmatism(*planet, 0U, differentiationParameters,
                                                                        workspace, deltaContinent);
    requireSimulationCondition(
        failures, deltaContinent.effectiveRecyclingThresholdMeters >= 9'000.0 && !deltaContinent.needsBasaltSubduction,
        "Thick mature continent preserves base mafic recycling threshold when plume cap is 0");
}

void checkTotalCrustCeilingAndHydrostaticSupport(int& failures) {
    requireSimulationNear(failures, "Unconfined total-crust magmatic ceiling matches 25.5 km",
                          columnTectonics::computeConfinedMagmaticTotalCrustCeilingMeters(0.0),
                          columnTectonics::unconfinedMagmaticTotalCrustCeilingMeters, 1.0, "m");
    requireSimulationNear(failures, "Continent-backed total-crust magmatic ceiling matches 33.5 km",
                          columnTectonics::computeConfinedMagmaticTotalCrustCeilingMeters(35'000.0),
                          columnTectonics::confinedMagmaticTotalCrustCeilingMeters, 1.0, "m");

    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 2U;
    auto planet = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, planet.has_value(), "Continental support test planet initializes");
    if (!planet) {
        return;
    }
    const double area = planet->grid->cellAreasSquareMeters[0U];
    planet->basaltThicknessMeters[0U] = 8'000.0;
    planet->basaltMassKilograms[0U] = 8'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
    planet->felsicThicknessMeters[0U] = 28'000.0;
    planet->felsicMassKilograms[0U] = 28'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area;
    planet->lithosphereThicknessMeters[0U] = 110'000.0;
    planet->cratonicKeelThicknessMeters[0U] = 0.0;
    planet->surfaceTemperatureKelvin[0U] = 288.0;
    planet->surfaceLiquidFraction[0U] = 0.0;
    planet->mantleTemperatureKelvin[0U] = 1650.0;
    planet->atmosphere.surfacePressurePascals = 101'325.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(*planet, 0U);

    const double elapsedSeconds = 4.5e9 * chronology::secondsPerJulianYear;
    const auto wetNonCraton =
        planetColumns::computeContinentalBrittleSupportForThickness(*planet, 0U, 28'000.0, elapsedSeconds, 1.0);
    const auto vacuumNonCraton =
        planetColumns::computeContinentalBrittleSupportForThickness(*planet, 0U, 28'000.0, elapsedSeconds, 0.0);
    const double wetTotalSupport =
        planetColumns::computeContinentalLithosphereSupportNewtonsPerMeter(*planet, 0U, elapsedSeconds, 1.0);
    planet->cratonicKeelThicknessMeters[0U] = 80'000.0;
    const auto dryCraton =
        planetColumns::computeContinentalBrittleSupportForThickness(*planet, 0U, 28'000.0, elapsedSeconds, 1.0);
    const double dryCratonTotalSupport =
        planetColumns::computeContinentalLithosphereSupportNewtonsPerMeter(*planet, 0U, elapsedSeconds, 1.0);
    requireSimulationCondition(
        failures,
        wetNonCraton.integratedSupportForceNewtonsPerMeter < vacuumNonCraton.integratedSupportForceNewtonsPerMeter &&
            wetNonCraton.integratedSupportForceNewtonsPerMeter < dryCraton.integratedSupportForceNewtonsPerMeter &&
            wetNonCraton.brittleCrustThicknessMeters < vacuumNonCraton.brittleCrustThicknessMeters &&
            wetTotalSupport < dryCratonTotalSupport,
        "Hydrostatic pore fluid and wet quartz/olivine BDT weaken non-cratonic margins relative to dry cratons "
        "and vacuum planets");

    // Verify anhydrous 1-bar CO2 planets and frozen 210 K Mars (700 Pa) retain exact dry support, dry T_e, and 0.0
    // fluvial denudation diffusivity even when callers omit explicit planetaryHydrationFraction.
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    const double gravity = planet->parameters.surfaceGravityMetersPerSecondSquared;
    const double felsicBuoyancyDensity = (mantleDensity - felsicDensity) * (felsicDensity / mantleDensity);
    const double felsicFactor = 0.5 * gravity * felsicBuoyancyDensity;

    auto dryCarbonDioxidePlanet = *planet;
    dryCarbonDioxidePlanet.cratonicKeelThicknessMeters[0U] = 0.0;
    dryCarbonDioxidePlanet.parameters.enableAtmosphere = true;
    dryCarbonDioxidePlanet.atmosphere.surfacePressurePascals = 101'325.0;
    dryCarbonDioxidePlanet.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    dryCarbonDioxidePlanet.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    dryCarbonDioxidePlanet.atmosphere.mantleWaterMassKilograms = 0.0;
    std::fill(dryCarbonDioxidePlanet.waterMassKilograms.begin(), dryCarbonDioxidePlanet.waterMassKilograms.end(), 0.0);
    dryCarbonDioxidePlanet.surfaceTemperatureKelvin[0U] = 288.0;

    const auto dryCarbonDioxideDefaultSupport =
        planetColumns::computeContinentalBrittleSupport(dryCarbonDioxidePlanet, 0U, elapsedSeconds);
    const auto dryCarbonDioxideZeroHydrationSupport =
        planetColumns::computeContinentalBrittleSupport(dryCarbonDioxidePlanet, 0U, elapsedSeconds, 0.0);
    const double dryCarbonDioxideElasticThickness =
        columnFlexure::computeEffectiveElasticThicknessMeters(dryCarbonDioxidePlanet, 0U, -1.0, -1.0, elapsedSeconds);
    const auto dryCarbonDioxideSpreading = columnTectonics::computeColumnLowerCrustSpreadingProperties(
        dryCarbonDioxidePlanet, 0U, gravity, felsicBuoyancyDensity, felsicFactor, elapsedSeconds);
    auto wetEarthPlanet = *planet;
    wetEarthPlanet.cratonicKeelThicknessMeters[0U] = 0.0;
    wetEarthPlanet.parameters.enableAtmosphere = true;
    wetEarthPlanet.atmosphere.surfacePressurePascals = 101'325.0;
    wetEarthPlanet.surfaceTemperatureKelvin[0U] = 288.0;
    const double wetEarthElasticThickness =
        columnFlexure::computeEffectiveElasticThicknessMeters(wetEarthPlanet, 0U, -1.0, -1.0, elapsedSeconds);
    requireSimulationNear(failures, "Dry 1-bar CO2 planet matches exact dry brittle support",
                          dryCarbonDioxideDefaultSupport.integratedSupportForceNewtonsPerMeter,
                          dryCarbonDioxideZeroHydrationSupport.integratedSupportForceNewtonsPerMeter, 1.0, "N/m");
    requireSimulationCondition(failures,
                               dryCarbonDioxideElasticThickness > wetEarthElasticThickness &&
                                   dryCarbonDioxideElasticThickness > 15'000.0 &&
                                   dryCarbonDioxideSpreading.denudationDiffusivitySquareMetersPerSecond == 0.0,
                               "Dry 1-bar CO2 planet keeps dry elastic thickness and exact zero fluvial denudation");

    auto frozenMarsPlanet = *planet;
    frozenMarsPlanet.cratonicKeelThicknessMeters[0U] = 0.0;
    frozenMarsPlanet.parameters.enableAtmosphere = true;
    frozenMarsPlanet.atmosphere.surfacePressurePascals = 700.0;
    frozenMarsPlanet.atmosphere.condensedSurfaceWaterMassKilograms = 5.0e18;
    frozenMarsPlanet.surfaceTemperatureKelvin[0U] = 210.0;
    const auto frozenMarsDefaultSupport =
        planetColumns::computeContinentalBrittleSupport(frozenMarsPlanet, 0U, elapsedSeconds);
    const auto frozenMarsDrySupport =
        planetColumns::computeContinentalBrittleSupport(frozenMarsPlanet, 0U, elapsedSeconds, 0.0);
    const double frozenMarsElasticThickness =
        columnFlexure::computeEffectiveElasticThicknessMeters(frozenMarsPlanet, 0U, -1.0, -1.0, elapsedSeconds);
    const auto frozenMarsSpreading = columnTectonics::computeColumnLowerCrustSpreadingProperties(
        frozenMarsPlanet, 0U, gravity, felsicBuoyancyDensity, felsicFactor, elapsedSeconds);
    requireSimulationNear(failures, "Frozen 210 K Mars (700 Pa) matches exact dry brittle support",
                          frozenMarsDefaultSupport.integratedSupportForceNewtonsPerMeter,
                          frozenMarsDrySupport.integratedSupportForceNewtonsPerMeter, 1.0, "N/m");
    requireSimulationCondition(failures,
                               frozenMarsElasticThickness > wetEarthElasticThickness &&
                                   frozenMarsSpreading.denudationDiffusivitySquareMetersPerSecond == 0.0,
                               "Frozen 210 K Mars retains dry elastic thickness and exact zero fluvial denudation");
}

void checkMantleHeadroomWaterRetentionAndStratigraphyParity(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    auto planet = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, planet.has_value(), "Parity and retention test planet initializes");
    if (!planet) {
        return;
    }

    auto singleCopy = *planet;
    auto rangeCopy = *planet;
    const std::size_t columnCount = planet->columnCount();
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(singleCopy, columnIndex);
    }
    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(rangeCopy, nullptr);
    const auto& singleExposed = singleCopy.stratigraphy.exposedSurface;
    const auto& rangeExposed = rangeCopy.stratigraphy.exposedSurface;
    const bool bitwiseExposedMatch =
        std::memcmp(singleExposed.exposedThicknessMeters.data(), rangeExposed.exposedThicknessMeters.data(),
                    columnCount * sizeof(float)) == 0 &&
        std::memcmp(singleExposed.exposedCrystallineMaficFraction.data(),
                    rangeExposed.exposedCrystallineMaficFraction.data(), columnCount * sizeof(float)) == 0 &&
        std::memcmp(singleExposed.exposedCrystallineFelsicFraction.data(),
                    rangeExposed.exposedCrystallineFelsicFraction.data(), columnCount * sizeof(float)) == 0 &&
        std::memcmp(singleExposed.exposedCoarseClasticFraction.data(), rangeExposed.exposedCoarseClasticFraction.data(),
                    columnCount * sizeof(float)) == 0 &&
        std::memcmp(singleExposed.exposedFineClasticFraction.data(), rangeExposed.exposedFineClasticFraction.data(),
                    columnCount * sizeof(float)) == 0 &&
        std::memcmp(singleExposed.exposedCarbonateFraction.data(), rangeExposed.exposedCarbonateFraction.data(),
                    columnCount * sizeof(float)) == 0 &&
        std::memcmp(singleExposed.exposedEvaporiteFraction.data(), rangeExposed.exposedEvaporiteFraction.data(),
                    columnCount * sizeof(float)) == 0 &&
        std::memcmp(singleExposed.exposedCementationFraction.data(), rangeExposed.exposedCementationFraction.data(),
                    columnCount * sizeof(float)) == 0;
    const bool bitwiseMatch =
        bitwiseExposedMatch &&
        std::memcmp(singleCopy.crustalAiryElevationMeters.data(), rangeCopy.crustalAiryElevationMeters.data(),
                    columnCount * sizeof(double)) == 0 &&
        std::memcmp(singleCopy.crustalThermalResistanceSquareMeterKelvinPerWatt.data(),
                    rangeCopy.crustalThermalResistanceSquareMeterKelvinPerWatt.data(),
                    columnCount * sizeof(double)) == 0 &&
        std::memcmp(singleCopy.crustalHydrostaticMomentKilogramsPerMeter.data(),
                    rangeCopy.crustalHydrostaticMomentKilogramsPerMeter.data(), columnCount * sizeof(double)) == 0;
    requireSimulationCondition(failures, bitwiseMatch,
                               "Scalar single-column stratigraphy refresh matches tiled range evaluation bitwise");

    // Independent petrology verification of pressure- and composition-controlled overriding-crust magmatic arc
    // differentiation (Jagoutz & Schmidt 2013; Kelemen & Behn 2016; Alonso-Perez et al. 2009; Chiaradia 2015; Farner &
    // Lee 2017; Annen et al. 2006; Hildreth & Moorbath 1988): verifies low-pressure and thick pure-mafic Kohistan/
    // Archean intra-oceanic baseline (0.33), smooth 0.40..0.80 GPa Moho pressure & 0.02..0.15 fertile felsic fraction
    // transition, continental-margin 1.00 MASH saturation, and exact surface-gravity scaling (Mars vs Earth vs 2g).
    {
        const double thinOceanicFraction = columnTectonics::computeOverridingCrustArcDifferentiationEfficiency(
            7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * 9.81, 0.0);
        const double thickPureMaficKohistanFraction =
            columnTectonics::computeOverridingCrustArcDifferentiationEfficiency(
                32'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * 9.81, 0.0);
        const double midTransitionFraction = columnTectonics::computeOverridingCrustArcDifferentiationEfficiency(
            (7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter +
             15'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) *
                9.81,
            0.67);
        const double matureContinentFraction = columnTectonics::computeOverridingCrustArcDifferentiationEfficiency(
            (7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter +
             30'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) *
                9.81,
            0.80);
        const double marsEquivalentCrustFraction = columnTectonics::computeOverridingCrustArcDifferentiationEfficiency(
            25'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * 3.72, 0.80);
        const double earthEquivalentCrustFraction = columnTectonics::computeOverridingCrustArcDifferentiationEfficiency(
            25'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * 9.81, 0.80);
        const double superEarthThinCrustFraction = columnTectonics::computeOverridingCrustArcDifferentiationEfficiency(
            (7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter +
             9'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) *
                19.62,
            0.55);
        requireSimulationCondition(
            failures,
            std::abs(thinOceanicFraction - 0.33) < 1.0e-12 &&
                std::abs(thickPureMaficKohistanFraction - 0.33) < 1.0e-12 && midTransitionFraction > 0.55 &&
                midTransitionFraction < 0.85 && std::abs(matureContinentFraction - 1.0) < 1.0e-12 &&
                marsEquivalentCrustFraction < earthEquivalentCrustFraction && superEarthThinCrustFraction > 0.95,
            "Pressure- and composition-controlled arc differentiation matches Kohistan 0.33 intra-oceanic & pure-mafic "
            "baseline, 0.40-0.80 GPa Moho pressure ramp, 1.00 continental MASH limit, and exact gravity scaling");
    }

    // Temperature- and mantle-mass-dependent deep-mantle nominally anhydrous water storage capacity (Dong, Fischer,
    // Stixrude & Lithgow-Bertelloni 2021; Hirschmann 2018; Bolfan-Casanova 2005; Hirschmann 2006): modern 1600 K mantle
    // retains ~200 ppm (~0.60 Earth oceans, within Hirschmann 2018's 0.55-0.95 OM budget), hot 1900 K Archean mantle
    // drops ~3.14x, dry planets cap at 36% of total water, and intense volcanic outgassing strictly honors both the
    // temperature-dependent storage floor and mass conservation.
    planet->atmosphere.minimumObservedMagmaOceanFraction = 0.0;
    const double totalWaterBefore = planet->atmosphere.mantleWaterMassKilograms +
                                    planet->atmosphere.atmosphericWaterVaporMassKilograms +
                                    planet->atmosphere.condensedSurfaceWaterMassKilograms;
    double totalMantleMass = 0.0;
    for (const double mass : planet->mantleMassKilograms) {
        totalMantleMass += mass;
    }
    const double modernStorageMass = columnAtmosphere::computeDeepMantleInaccessibleWaterStorageMassKilograms(
        totalMantleMass, totalWaterBefore, 1600.0);
    const double archeanStorageMass = columnAtmosphere::computeDeepMantleInaccessibleWaterStorageMassKilograms(
        totalMantleMass, totalWaterBefore, 1900.0);
    const double dryPlanetStorageMass =
        columnAtmosphere::computeDeepMantleInaccessibleWaterStorageMassKilograms(totalMantleMass, 1.0e19, 1600.0);
    requireSimulationCondition(
        failures,
        modernStorageMass > 2.5 * archeanStorageMass && modernStorageMass < 3.8 * archeanStorageMass &&
            std::abs(dryPlanetStorageMass - 0.36 * 1.0e19) < 1.0e6,
        "Deep-mantle water storage capacity decays ~3.17x across 1600->1900 K (Dong et al. 2021) and respects dry "
        "fractional retention cap");

    auto runOutgassingAtMantleTemperature = [&](double mantleTemperatureKelvin) {
        auto state = *planet;
        for (std::uint32_t cellIndex = 0U; cellIndex < state.columnCount(); ++cellIndex) {
            state.mantleTemperatureKelvin[cellIndex] = mantleTemperatureKelvin;
            state.mantleInternalEnergyJoules[cellIndex] =
                state.mantleMassKilograms[cellIndex] *
                planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin);
        }
        columnAtmosphere::VolcanicAtmosphereForcing forcing{};
        forcing.ridgeBasaltEmplacedKilograms = 1.5 * totalMantleMass;
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
        };
        auto outgassingResult = columnAtmosphere::evolveColumnAtmosphere(state, interval, forcing, {}, nullptr, false);
        double spatialWaterAfter = 0.0;
        for (const double water : state.waterMassKilograms) {
            spatialWaterAfter += water;
        }
        const double totalWaterAfter = state.atmosphere.mantleWaterMassKilograms +
                                       state.atmosphere.atmosphericWaterVaporMassKilograms +
                                       state.atmosphere.condensedSurfaceWaterMassKilograms + spatialWaterAfter;
        return std::tuple<bool, double, double>{outgassingResult.has_value(), state.atmosphere.mantleWaterMassKilograms,
                                                totalWaterAfter};
    };
    const auto [modernOutgasOk, modernRetainedWater, modernTotalWaterAfter] = runOutgassingAtMantleTemperature(1600.0);
    const auto [hotOutgasOk, hotRetainedWater, hotTotalWaterAfter] = runOutgassingAtMantleTemperature(1900.0);
    requireSimulationCondition(failures, modernOutgasOk && hotOutgasOk, "Intense volcanic outgassing step succeeds");
    if (modernOutgasOk && hotOutgasOk) {
        requireSimulationCondition(
            failures,
            modernRetainedWater >= 0.99 * modernStorageMass && hotRetainedWater >= 0.99 * archeanStorageMass &&
                modernRetainedWater > 2.0 * hotRetainedWater,
            "Secular volcanic outgassing preserves Dong et al. (2021) temperature-dependent deep-mantle water storage");
        requireSimulationNear(failures, "Volcanic water outgassing conserves total water mass (1600 K)",
                              modernTotalWaterAfter, totalWaterBefore, 1.0e-12 * totalWaterBefore, "kg");
        requireSimulationNear(failures, "Volcanic water outgassing conserves total water mass (1900 K)",
                              hotTotalWaterAfter, totalWaterBefore, 1.0e-12 * totalWaterBefore, "kg");
    }

    auto serialMantle = *planet;
    auto parallelMantle = *planet;
    const auto& grid = *serialMantle.grid;
    for (std::uint32_t cellIndex = 0U; cellIndex < serialMantle.columnCount(); ++cellIndex) {
        const double temperature = (cellIndex == 0U) ? 1450.0 : 1850.0;
        serialMantle.mantleTemperatureKelvin[cellIndex] = temperature;
        serialMantle.mantleInternalEnergyJoules[cellIndex] =
            serialMantle.mantleMassKilograms[cellIndex] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(temperature);
    }
    parallelMantle.mantleTemperatureKelvin = serialMantle.mantleTemperatureKelvin;
    parallelMantle.mantleInternalEnergyJoules = serialMantle.mantleInternalEnergyJoules;
    std::vector<core::Vector3Double> convergentVelocity(serialMantle.columnCount(), core::Vector3Double{});
    const core::Vector3Double targetDirection = grid.cellDirections[0U];
    for (std::uint32_t cellIndex = 1U; cellIndex < serialMantle.columnCount(); ++cellIndex) {
        const core::Vector3Double originDirection = grid.cellDirections[cellIndex];
        const double projection = targetDirection.coordinateX * originDirection.coordinateX +
                                  targetDirection.coordinateY * originDirection.coordinateY +
                                  targetDirection.coordinateZ * originDirection.coordinateZ;
        const core::Vector3Double tangent{targetDirection.coordinateX - projection * originDirection.coordinateX,
                                          targetDirection.coordinateY - projection * originDirection.coordinateY,
                                          targetDirection.coordinateZ - projection * originDirection.coordinateZ};
        const double length =
            std::sqrt(tangent.coordinateX * tangent.coordinateX + tangent.coordinateY * tangent.coordinateY +
                      tangent.coordinateZ * tangent.coordinateZ);
        if (length > 1.0e-12) {
            const double scale = 3.0e-9 / length;
            convergentVelocity[cellIndex] = {scale * tangent.coordinateX, scale * tangent.coordinateY,
                                             scale * tangent.coordinateZ};
        }
    }
    const auto runAdvection = [&](planetColumns::PlanetColumns& target, core::WorkQueue* workQueue) {
        columnMantle::MantleAdvectionContext context{};
        columnMantle::MantleTransportWorkspace workspace{};
        columnMantle::detail::computeMantleAdvectionAndOverturningMassFluxes(
            target, convergentVelocity, 5.0e6 * chronology::secondsPerJulianYear, context, workspace, workQueue);
        columnMantle::detail::applyMantleAdvectionAndOverturningSubstep(target, context, workspace, workQueue);
    };
    const auto sumMantleEnergy = [](const planetColumns::PlanetColumns& target) {
        double total = 0.0;
        for (const double energy : target.mantleInternalEnergyJoules) {
            total += energy;
        }
        return total;
    };
    const double mantleEnergyBefore = sumMantleEnergy(serialMantle);
    core::WorkQueue workQueue(4U);
    runAdvection(serialMantle, nullptr);
    runAdvection(parallelMantle, &workQueue);
    const double mantleEnergyAfter = sumMantleEnergy(serialMantle);
    requireSimulationNear(failures, "Convergent mantle advection conserves mantle energy", mantleEnergyAfter,
                          mantleEnergyBefore, 1.0e-14 * mantleEnergyBefore, "J");
    requireSimulationCondition(failures,
                               serialMantle.mantleTemperatureKelvin[0U] >= 1400.0 &&
                                   std::memcmp(serialMantle.mantleInternalEnergyJoules.data(),
                                               parallelMantle.mantleInternalEnergyJoules.data(),
                                               serialMantle.columnCount() * sizeof(double)) == 0,
                               "Mantle convergence headroom limiter prevents undercooling spikes with 1T == 4T parity");
}

} // namespace

int runColumnGeodynamicsCalibrationCoreTests() {
    int failures = 0;
    checkPrimordialEquilibriumAndCoreSuperheat(failures);
    checkSmoothMohoEclogitizationAndRecycling(failures);
    checkTotalCrustCeilingAndHydrostaticSupport(failures);
    checkMantleHeadroomWaterRetentionAndStratigraphyParity(failures);
    return failures;
}

} // namespace derivean::simulation::test
