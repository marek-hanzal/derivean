// Cohesive Wave 2B verification suite (1,114 lines): verifies strictly local sea-ice & H2O/silicate vapor latent heat,
// mass-conserving continental ice sheets with eustasy/GIA/Archimedes grounding-line routing, carbonate & ice-sheet
// Airy + flexural loading, H2O & N2 subduction regassing + zero-anchor spatial carbonate withdrawal, submarine flexure
// restoring stiffness without 1.435x Hydrosphere #2 amplification, grazing-stencil & multi-row trench load guards,
// non-converged flexure PCG rejection, tightened short-step 10s DayTime energy balance check, and 1T == 4T determinism.
#include "SimulationTestSupport.hpp"
#include "planet-columns/RockCycleTestHelpers.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-flexure/fn/TrenchFlexuralLoad.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/BuildDepressionMergeTree.hpp"
#include "column-hydrosphere/fn/EvaluateColumnSeaIce.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "column-hydrosphere/fn/RouteBasinFillSpillMerge.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

constexpr double referenceWaterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
constexpr double referenceMantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
constexpr double referenceBasaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
constexpr double referenceFelsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

void synchronizeVolatileEnergyAndAtmosphere(planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, workQueue);
    const auto balance = planetColumns::computePlanetColumnBalance(columns, workQueue);
    columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
            columns.atmosphere, surfaceSummary.meanSurfaceTemperatureKelvin, balance.meanMantleTemperatureKelvin,
            surfaceSummary.totalSpatialSurfaceWaterMassKilograms, surfaceSummary.totalSpatialSurfaceIceMassKilograms);
    columns.atmosphere.lastEquilibratedMantleTemperatureKelvin = balance.meanMantleTemperatureKelvin;
    columnAtmosphere::refreshDerivedAtmosphereState(
        columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
        surfaceSummary.totalSurfaceAreaSquareMeters, surfaceSummary.meanSurfaceTemperatureKelvin,
        surfaceSummary.meanBareBondAlbedo, surfaceSummary.totalSpatialSurfaceWaterMassKilograms);
}

void checkLocalizedSeaIceAndVaporLatentHeat(int& failures, core::WorkQueue& workQueue) {
    // 1a. Polar sea-ice freezing and melting transfer exact 0.0 J to dry equatorial 35 km continental columns while
    //     conserving planetary energy to < 1e-12.
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 288.0, true);
    requireSimulationCondition(failures, built.has_value(), "Localized latent-heat test planet initializes");
    if (!built) {
        return;
    }
    auto columns = *built;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    std::vector<std::uint32_t> polarOceanCells;
    std::vector<std::uint32_t> equatorialDryContinentCells;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isPolarOcean = std::abs(direction.coordinateY) > 0.72;
        const bool isEquatorialContinent = std::abs(direction.coordinateY) < 0.35;
        if (isPolarOcean) {
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 0.0, 360.0, 255.0);
            columns.waterMassKilograms[cellIndex] = 2'500.0 * area * referenceWaterDensity;
            polarOceanCells.push_back(cellIndex);
        } else if (isEquatorialContinent) {
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 35'000.0, 460.0, 298.0);
            columns.waterMassKilograms[cellIndex] = 0.0;
            equatorialDryContinentCells.push_back(cellIndex);
        } else {
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 0.0, 390.0, 286.0);
            columns.waterMassKilograms[cellIndex] = 2'500.0 * area * referenceWaterDensity;
        }
    }
    planetColumns::computeColumnIsostasy(columns, &workQueue);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(columns, 40.0, 100'000.0, 285.0);
    synchronizeVolatileEnergyAndAtmosphere(columns, &workQueue);

    const auto beforeFreeze = columns;
    const auto freezeResult = columnHydrosphere::evaluateColumnSeaIce(columns, 0.0, &workQueue);
    const auto freezeVerified = planetColumns::verifyPlanetColumnStep(beforeFreeze, columns, &workQueue);
    const auto freezeBalanceBefore = planetColumns::computePlanetColumnBalance(beforeFreeze, &workQueue);
    const auto freezeBalanceAfter = planetColumns::computePlanetColumnBalance(columns, &workQueue);
    const double freezeEnergyRelativeDrift =
        std::abs(freezeBalanceAfter.totalInternalEnergyJoules - freezeBalanceBefore.totalInternalEnergyJoules) /
        std::max(freezeBalanceBefore.totalInternalEnergyJoules, 1.0);

    double maximumDryContinentEnergyLeakFreeze = 0.0;
    double maximumDryContinentTemperatureLeakFreeze = 0.0;
    for (const std::uint32_t dryCell : equatorialDryContinentCells) {
        maximumDryContinentEnergyLeakFreeze =
            std::max(maximumDryContinentEnergyLeakFreeze, std::abs(columns.crustInternalEnergyJoules[dryCell] -
                                                                   beforeFreeze.crustInternalEnergyJoules[dryCell]));
        maximumDryContinentTemperatureLeakFreeze = std::max(
            maximumDryContinentTemperatureLeakFreeze,
            std::abs(columns.surfaceTemperatureKelvin[dryCell] - beforeFreeze.surfaceTemperatureKelvin[dryCell]));
    }
    double minimumPolarWarmingKelvin = 1.0e9;
    for (const std::uint32_t polarCell : polarOceanCells) {
        minimumPolarWarmingKelvin =
            std::min(minimumPolarWarmingKelvin,
                     columns.surfaceTemperatureKelvin[polarCell] - beforeFreeze.surfaceTemperatureKelvin[polarCell]);
    }

    // Warm polar oceans to 276 K and verify localized melting also leaks exact 0.0 J to dry equatorial continents.
    for (const std::uint32_t polarCell : polarOceanCells) {
        rockCycle::configureColumnCrustAndThermalState(columns, polarCell, 7'000.0, 0.0, 410.0, 276.0);
    }
    synchronizeVolatileEnergyAndAtmosphere(columns, &workQueue);
    const auto beforeMelt = columns;
    const auto meltResult =
        columnHydrosphere::evaluateColumnSeaIce(columns, freezeResult.totalSeaIceMassKilograms, &workQueue);
    const auto meltVerified = planetColumns::verifyPlanetColumnStep(beforeMelt, columns, &workQueue);
    double maximumDryContinentEnergyLeakMelt = 0.0;
    for (const std::uint32_t dryCell : equatorialDryContinentCells) {
        maximumDryContinentEnergyLeakMelt =
            std::max(maximumDryContinentEnergyLeakMelt, std::abs(columns.crustInternalEnergyJoules[dryCell] -
                                                                 beforeMelt.crustInternalEnergyJoules[dryCell]));
    }
    if (currentTest.verbose) {
        std::printf("  [Local Sea-Ice Latent] ice=%.3e kg freezeDryLeak=%.2e J meltDryLeak=%.2e J polarWarmMin=+%.3f K "
                    "energyDrift=%.2e\n",
                    freezeResult.totalSeaIceMassKilograms, maximumDryContinentEnergyLeakFreeze,
                    maximumDryContinentEnergyLeakMelt, minimumPolarWarmingKelvin, freezeEnergyRelativeDrift);
    }
    requireSimulationCondition(
        failures,
        freezeVerified.has_value() && meltVerified.has_value() && !polarOceanCells.empty() &&
            !equatorialDryContinentCells.empty() && freezeResult.totalSeaIceMassKilograms > 1.0e15 &&
            freezeResult.fusionLatentEnergyIntoCrustJoules > 0.0 && meltResult.totalSeaIceMassKilograms == 0.0 &&
            meltResult.fusionLatentEnergyIntoCrustJoules < 0.0 && minimumPolarWarmingKelvin > 1.0e-3 &&
            maximumDryContinentEnergyLeakFreeze == 0.0 && maximumDryContinentTemperatureLeakFreeze == 0.0 &&
            maximumDryContinentEnergyLeakMelt == 0.0 && freezeEnergyRelativeDrift < 1.0e-12,
        "Polar sea-ice freezing and melting transfer exact 0.0 J to dry equatorial continents and conserve energy");

    // 1b. Localized H2O evaporation cools wet ocean columns while leaving dry desert continents at exact 0.0 J delta.
    auto evaporationPlanet = *built;
    std::vector<std::uint32_t> wetCells;
    std::vector<std::uint32_t> dryDesertCells;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = evaporationPlanet.grid->cellDirections[cellIndex];
        const double area = evaporationPlanet.grid->cellAreasSquareMeters[cellIndex];
        if (direction.coordinateX < 0.0) {
            rockCycle::configureColumnCrustAndThermalState(evaporationPlanet, cellIndex, 7'000.0, 0.0, 420.0, 355.0);
            evaporationPlanet.waterMassKilograms[cellIndex] = 2'000.0 * area * referenceWaterDensity;
            wetCells.push_back(cellIndex);
        } else {
            rockCycle::configureColumnCrustAndThermalState(evaporationPlanet, cellIndex, 7'000.0, 35'000.0, 460.0,
                                                           355.0);
            evaporationPlanet.waterMassKilograms[cellIndex] = 0.0;
            dryDesertCells.push_back(cellIndex);
        }
    }
    planetColumns::computeColumnIsostasy(evaporationPlanet, &workQueue);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(evaporationPlanet, 100.0, 100'000.0, 355.0);
    evaporationPlanet.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    synchronizeVolatileEnergyAndAtmosphere(evaporationPlanet, &workQueue);

    const auto beforeEvaporation = evaporationPlanet;
    const double evaporatedMass = columnAtmosphere::closeSurfaceWaterVaporEquilibrium(evaporationPlanet, &workQueue);
    const auto evaporationVerified =
        planetColumns::verifyPlanetColumnStep(beforeEvaporation, evaporationPlanet, &workQueue);
    double maximumDryDesertEvaporationLeak = 0.0;
    for (const std::uint32_t dryCell : dryDesertCells) {
        maximumDryDesertEvaporationLeak =
            std::max(maximumDryDesertEvaporationLeak, std::abs(evaporationPlanet.crustInternalEnergyJoules[dryCell] -
                                                               beforeEvaporation.crustInternalEnergyJoules[dryCell]));
    }
    double maximumWetOceanCooling = 0.0;
    for (const std::uint32_t wetCell : wetCells) {
        maximumWetOceanCooling =
            std::max(maximumWetOceanCooling, beforeEvaporation.surfaceTemperatureKelvin[wetCell] -
                                                 evaporationPlanet.surfaceTemperatureKelvin[wetCell]);
    }
    if (currentTest.verbose) {
        std::printf("  [Local Water Evap] evapMass=%.3e kg wetCoolMax=%.3f K dryDesertLeak=%.2e J verified=%d\n",
                    evaporatedMass, maximumWetOceanCooling, maximumDryDesertEvaporationLeak,
                    evaporationVerified.has_value() ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        evaporationVerified.has_value() && evaporatedMass > 1.0e17 && maximumWetOceanCooling > 0.25 &&
            maximumDryDesertEvaporationLeak == 0.0,
        "Surface water evaporation exchanges latent heat strictly within wet evaporating columns (0.0 J on dry land)");

    // 1c. Local hot-column silicate rock-vapor equilibrium responds to a 3200 K molten patch on a cool 300 K planet.
    auto hotPatchPlanet = *built;
    std::vector<std::uint32_t> hotMoltenCells;
    std::vector<std::uint32_t> coolSolidCells;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        hotPatchPlanet.waterMassKilograms[cellIndex] = 0.0;
        if (hotPatchPlanet.grid->cellDirections[cellIndex].coordinateX > 0.90) {
            rockCycle::configureColumnCrustAndThermalState(hotPatchPlanet, cellIndex, 10'000.0, 0.0, 3'200.0, 3'200.0);
            hotMoltenCells.push_back(cellIndex);
        } else {
            rockCycle::configureColumnCrustAndThermalState(hotPatchPlanet, cellIndex, 7'000.0, 20'000.0, 420.0, 300.0);
            coolSolidCells.push_back(cellIndex);
        }
    }
    planetColumns::computeColumnIsostasy(hotPatchPlanet, &workQueue);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(hotPatchPlanet, 100.0, 100'000.0, 300.0);
    synchronizeVolatileEnergyAndAtmosphere(hotPatchPlanet, &workQueue);

    const auto beforeSilicateVapor = hotPatchPlanet;
    static_cast<void>(columnAtmosphere::closeSurfaceWaterVaporEquilibrium(hotPatchPlanet, &workQueue));
    const auto silicateVaporVerified =
        planetColumns::verifyPlanetColumnStep(beforeSilicateVapor, hotPatchPlanet, &workQueue);
    // Cool solid columns must NEVER vaporize basalt (only hot 3200 K columns lose basalt; minor rock-rain condensation
    // onto cool columns on subsequent closure iterations is physical and strictly increases basalt mass).
    double coolCellBasaltLoss = 0.0;
    double hotCellBasaltLoss = 0.0;
    for (const std::uint32_t coolCell : coolSolidCells) {
        coolCellBasaltLoss = std::max(coolCellBasaltLoss, beforeSilicateVapor.basaltMassKilograms[coolCell] -
                                                              hotPatchPlanet.basaltMassKilograms[coolCell]);
    }
    for (const std::uint32_t hotCell : hotMoltenCells) {
        hotCellBasaltLoss += std::max(0.0, beforeSilicateVapor.basaltMassKilograms[hotCell] -
                                               hotPatchPlanet.basaltMassKilograms[hotCell]);
    }
    if (currentTest.verbose) {
        std::printf("  [Local Silicate Vapor] hotCells=%zu SiO_vapor=%.3e kg hotLost=%.3e kg coolLost=%.2e kg\n",
                    hotMoltenCells.size(), hotPatchPlanet.atmosphere.atmosphericSilicateVaporMassKilograms,
                    hotCellBasaltLoss, coolCellBasaltLoss);
    }
    requireSimulationCondition(
        failures,
        silicateVaporVerified.has_value() && !hotMoltenCells.empty() &&
            hotPatchPlanet.atmosphere.atmosphericSilicateVaporMassKilograms > 1.0e14 && hotCellBasaltLoss > 1.0e14 &&
            coolCellBasaltLoss == 0.0,
        "Local 3200 K molten columns generate silicate rock vapor on a 300 K planet without vaporizing cool crust");
}

void checkContinentalIceSheetsEustasyGlacialIsostasyAndBasinConservation(int& failures, core::WorkQueue& workQueue) {
    // 2a. Continental ice sheet growth withdraws exact ocean H2O mass (eustatic drop), exchanges local fusion latent
    //     heat, and depresses glaciated bedrock via GIA; warming melts the ice back into oceans with GIA rebound.
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 285.0, true);
    requireSimulationCondition(failures, built.has_value(), "Continental ice-sheet test planet initializes");
    if (!built) {
        return;
    }
    auto columns = *built;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    std::vector<std::uint32_t> coldContinentCells;
    std::vector<std::uint32_t> warmContinentCells;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isColdPolarLand = direction.coordinateY > 0.60 && direction.coordinateX > -0.10;
        const bool isWarmEquatorialLand = std::abs(direction.coordinateY) < 0.25 && direction.coordinateX > 0.45;
        if (isColdPolarLand) {
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 30'000.0, 380.0, 250.0);
            columns.waterMassKilograms[cellIndex] = 0.0;
            coldContinentCells.push_back(cellIndex);
        } else if (isWarmEquatorialLand) {
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 26'000.0, 420.0, 296.0);
            columns.waterMassKilograms[cellIndex] = 0.0;
            warmContinentCells.push_back(cellIndex);
        } else {
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 0.0, 390.0, 286.0);
            columns.waterMassKilograms[cellIndex] = 2'000.0 * area * referenceWaterDensity;
        }
    }
    planetColumns::computeColumnIsostasy(columns, &workQueue);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(columns, 40.0, 100'000.0, 284.0);
    synchronizeVolatileEnergyAndAtmosphere(columns, &workQueue);

    // Equilibrate initial ocean level cleanly before measuring eustatic drop and GIA bedrock depression.
    const time::PhysicalInterval initialLevelInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{0},
    };
    auto leveled = columnHydrosphere::evolveColumnHydrosphere(columns, initialLevelInterval, {}, &workQueue, false);
    requireSimulationCondition(failures, leveled.has_value(), "Initial ocean level equilibrates before glaciation");
    if (!leveled) {
        return;
    }
    synchronizeVolatileEnergyAndAtmosphere(columns, &workQueue);

    const auto beforeGlaciation = columns;
    const double initialOceanWaterMass = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns, &workQueue);
    const double initialTotalWaterEquivalent =
        columnHydrosphere::sumTotalSpatialSurfaceWaterEquivalentMassKilograms(columns, &workQueue);
    const double initialBasinSurface = leveled->maximumBasinSurfaceElevationMeters;

    const time::PhysicalInterval glacialGrowthInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(50'000.0 * chronology::secondsPerJulianYear)},
    };
    auto glaciated = columnHydrosphere::evolveColumnHydrosphere(columns, glacialGrowthInterval, {}, &workQueue, true);
    const auto glaciationVerified = planetColumns::verifyPlanetColumnStep(beforeGlaciation, columns, &workQueue);
    requireSimulationCondition(failures, glaciated.has_value() && glaciationVerified.has_value(),
                               "Continental ice-sheet accumulation step succeeds with exact balance closure");
    if (!glaciated || !glaciationVerified) {
        return;
    }

    const double accumulatedContinentalIceMass =
        columnHydrosphere::sumSpatialContinentalIceMassKilograms(columns, &workQueue);
    const double postGlaciationOceanWaterMass =
        columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns, &workQueue);
    const double postGlaciationTotalWaterEquivalent =
        columnHydrosphere::sumTotalSpatialSurfaceWaterEquivalentMassKilograms(columns, &workQueue);
    const double eustaticWaterWithdrawn = initialOceanWaterMass - postGlaciationOceanWaterMass;
    const double eustaticSeaLevelDropMeters = initialBasinSurface - glaciated->maximumBasinSurfaceElevationMeters;

    double maximumIceThicknessMeters = 0.0;
    double minimumGlaciatedBedrockDeltaMeters = 1.0e9;
    double maximumWarmLandTemperatureDelta = 0.0;
    for (const std::uint32_t iceCell : coldContinentCells) {
        const double area = grid.cellAreasSquareMeters[iceCell];
        const double thickness =
            columns.surfaceIceMassKilograms[iceCell] / (area * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter);
        maximumIceThicknessMeters = std::max(maximumIceThicknessMeters, thickness);
        if (thickness > 100.0) {
            minimumGlaciatedBedrockDeltaMeters =
                std::min(minimumGlaciatedBedrockDeltaMeters,
                         columns.elevationMeters[iceCell] - beforeGlaciation.elevationMeters[iceCell]);
        }
    }
    for (const std::uint32_t warmCell : warmContinentCells) {
        maximumWarmLandTemperatureDelta =
            std::max(maximumWarmLandTemperatureDelta, std::abs(columns.surfaceTemperatureKelvin[warmCell] -
                                                               beforeGlaciation.surfaceTemperatureKelvin[warmCell]));
    }

    // Now warm the glaciated continent to 292 K and melt the ice sheet -> eustatic rise + GIA bedrock rebound.
    for (const std::uint32_t iceCell : coldContinentCells) {
        rockCycle::configureColumnCrustAndThermalState(columns, iceCell, 7'000.0, 30'000.0, 420.0, 292.0);
    }
    synchronizeVolatileEnergyAndAtmosphere(columns, &workQueue);
    const auto beforeDeglaciation = columns;
    const double preMeltOceanWaterMass = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns, &workQueue);
    const double preMeltContinentalIceMass =
        columnHydrosphere::sumSpatialContinentalIceMassKilograms(columns, &workQueue);
    auto deglaciated = columnHydrosphere::evolveColumnHydrosphere(columns, glacialGrowthInterval, {}, &workQueue, true);
    const auto deglaciationVerified = planetColumns::verifyPlanetColumnStep(beforeDeglaciation, columns, &workQueue);
    const double postMeltOceanWaterMass = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns, &workQueue);
    const double postMeltContinentalIceMass =
        columnHydrosphere::sumSpatialContinentalIceMassKilograms(columns, &workQueue);
    double maximumGlaciatedReboundMeters = -1.0e9;
    for (const std::uint32_t iceCell : coldContinentCells) {
        if (beforeDeglaciation.surfaceIceMassKilograms[iceCell] > 0.0) {
            maximumGlaciatedReboundMeters =
                std::max(maximumGlaciatedReboundMeters,
                         columns.elevationMeters[iceCell] - beforeDeglaciation.elevationMeters[iceCell]);
        }
    }

    const double massConservationRelativeError =
        std::abs(postGlaciationTotalWaterEquivalent - initialTotalWaterEquivalent) /
        std::max(initialTotalWaterEquivalent, 1.0);
    const double eustaticMassMatchRelativeError =
        std::abs(eustaticWaterWithdrawn - accumulatedContinentalIceMass) / std::max(accumulatedContinentalIceMass, 1.0);
    if (currentTest.verbose) {
        std::printf("  [Continental Ice + GIA] iceMass=%.3e kg maxH=%.0f m eustaticDrop=%.2f m giaMin=%.1f m "
                    "reboundMax=+%.1f m warmLandLeak=%.2e K massErr=%.2e\n",
                    accumulatedContinentalIceMass, maximumIceThicknessMeters, eustaticSeaLevelDropMeters,
                    minimumGlaciatedBedrockDeltaMeters, maximumGlaciatedReboundMeters, maximumWarmLandTemperatureDelta,
                    massConservationRelativeError);
    }
    requireSimulationCondition(
        failures,
        deglaciated.has_value() && deglaciationVerified.has_value() && accumulatedContinentalIceMass > 1.0e18 &&
            maximumIceThicknessMeters > 200.0 && eustaticSeaLevelDropMeters > 5.0 &&
            eustaticMassMatchRelativeError < 1.0e-12 && massConservationRelativeError < 1.0e-13 &&
            minimumGlaciatedBedrockDeltaMeters < -50.0 && maximumWarmLandTemperatureDelta == 0.0 &&
            postMeltContinentalIceMass < 0.25 * preMeltContinentalIceMass &&
            postMeltOceanWaterMass > preMeltOceanWaterMass + 0.70 * preMeltContinentalIceMass &&
            maximumGlaciatedReboundMeters > 40.0,
        "Continental ice sheets withdraw exact ocean H2O (eustatic drop), exchange strictly local fusion latent heat, "
        "produce GIA bedrock depression, and rebound + return meltwater cleanly on warming");

    // 2b. routeBasinFillSpillMerge preserves surfaceIceMassKilograms across drying sea-ice cells (local melt, 0.0 J on
    //     dry distant cells) and across marine transgression onto grounded continental ice sheets (exact H2O closure).
    auto basinColumns = *built;
    std::uint32_t dryingSeaIceCell = cellCount;
    std::uint32_t floodedContinentalIceCell = cellCount;
    std::uint32_t distantDryObserverCell = cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        if (direction.coordinateX > 0.75) {
            rockCycle::configureColumnCrustAndThermalState(basinColumns, cellIndex, 7'000.0, 32'000.0, 400.0, 275.0);
            basinColumns.waterMassKilograms[cellIndex] = 0.0;
            if (dryingSeaIceCell == cellCount) {
                dryingSeaIceCell = cellIndex;
                // Place perched water + sea ice on this high cell so routing drains it completely.
                basinColumns.waterMassKilograms[cellIndex] = 30.0 * area * referenceWaterDensity;
                basinColumns.surfaceIceMassKilograms[cellIndex] =
                    5.0 * area * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter;
                basinColumns.surfaceIceFraction[cellIndex] = 0.85;
            } else if (distantDryObserverCell == cellCount) {
                distantDryObserverCell = cellIndex;
            }
        } else if (direction.coordinateX < -0.75) {
            rockCycle::configureColumnCrustAndThermalState(basinColumns, cellIndex, 7'000.0, 0.0, 380.0, 265.0);
            basinColumns.waterMassKilograms[cellIndex] = 0.0;
            if (floodedContinentalIceCell == cellCount) {
                floodedContinentalIceCell = cellIndex;
                // Low dry basin with 100 m grounded continental ice that will be overtopped by 2,500 m ocean inflow.
                basinColumns.surfaceIceMassKilograms[cellIndex] =
                    100.0 * area * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter;
                basinColumns.surfaceIceFraction[cellIndex] = 0.6;
            }
        } else {
            rockCycle::configureColumnCrustAndThermalState(basinColumns, cellIndex, 7'000.0, 0.0, 390.0, 285.0);
            basinColumns.waterMassKilograms[cellIndex] = 2'500.0 * area * referenceWaterDensity;
        }
    }
    planetColumns::computeColumnIsostasy(basinColumns, &workQueue);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(basinColumns, 40.0, 100'000.0, 280.0);
    synchronizeVolatileEnergyAndAtmosphere(basinColumns, &workQueue);

    const auto beforeBasinRoute = basinColumns;
    const double initialGroundedIce = basinColumns.surfaceIceMassKilograms[floodedContinentalIceCell];
    const auto basinBalanceBefore = planetColumns::computePlanetColumnBalance(basinColumns, &workQueue);
    const auto releveled = columnHydrosphere::relevelHydrostaticSurfaceBasins(basinColumns, {}, &workQueue, true);
    const auto basinVerified = planetColumns::verifyPlanetColumnStep(beforeBasinRoute, basinColumns, &workQueue);
    const auto basinBalanceAfter = planetColumns::computePlanetColumnBalance(basinColumns, &workQueue);
    const double observerEnergyDrift = std::abs(basinColumns.crustInternalEnergyJoules[distantDryObserverCell] -
                                                beforeBasinRoute.crustInternalEnergyJoules[distantDryObserverCell]);
    const double totalWaterMassDrift = std::abs(basinBalanceAfter.totalConservedWaterMassKilograms -
                                                basinBalanceBefore.totalConservedWaterMassKilograms) /
                                       std::max(basinBalanceBefore.totalConservedWaterMassKilograms, 1.0);
    requireSimulationCondition(
        failures,
        releveled.has_value() && basinVerified.has_value() && dryingSeaIceCell < cellCount &&
            floodedContinentalIceCell < cellCount && distantDryObserverCell < cellCount &&
            basinColumns.waterMassKilograms[dryingSeaIceCell] == 0.0 &&
            basinColumns.surfaceIceMassKilograms[dryingSeaIceCell] == 0.0 &&
            basinColumns.surfaceTemperatureKelvin[dryingSeaIceCell] <
                beforeBasinRoute.surfaceTemperatureKelvin[dryingSeaIceCell] &&
            basinColumns.waterMassKilograms[floodedContinentalIceCell] > initialGroundedIce &&
            basinColumns.surfaceIceMassKilograms[floodedContinentalIceCell] == initialGroundedIce &&
            observerEnergyDrift == 0.0 && totalWaterMassDrift < 1.0e-14,
        "routeBasinFillSpillMerge melts stranded sea ice locally (0.0 J on distant dry cells) and conserves grounded "
        "continental ice across marine transgression with zero silent clipping");
}

void checkCarbonateAndContinentalIceIsostasyAndFlexure(int& failures, core::WorkQueue& workQueue) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 270.0, false);
    requireSimulationCondition(failures, built.has_value(), "Carbonate/ice isostasy fixture initializes");
    if (!built) {
        return;
    }
    const auto& grid = *built->grid;
    const std::uint32_t cellCount = built->columnCount();
    const double totalSolidAngle = 4.0 * std::numbers::pi;

    // 3a. Exact analytical Airy limit (T_e == 0) for carbonate platform mass (rho_CaCO3 = 2710 kg/m^3, M_CaCO3/M_CO2)
    //     and continental ice-sheet mass (rho_ice = 916.7 kg/m^3): Delta z = -(rho_load / rho_m) * h_load.
    auto airyBase = *built;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        rockCycle::configureColumnCrustAndThermalState(airyBase, cellIndex, 7'000.0, 20'000.0, 900.0, 800.0);
        airyBase.mantleTemperatureKelvin[cellIndex] = 1'600.0;
        airyBase.surfaceLiquidFraction[cellIndex] = 0.85; // Forces T_e == 0 exact Airy limit.
        airyBase.waterMassKilograms[cellIndex] = 0.0;
        airyBase.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] =
            7'000.0 * referenceBasaltDensity + 20'000.0 * referenceFelsicDensity;
    }
    planetColumns::computeColumnIsostasy(airyBase, &workQueue);

    const std::uint32_t loadedCell = 0U;
    const double cellArea = grid.cellAreasSquareMeters[loadedCell];
    const double cellSolidAngleShare = grid.cellSolidAnglesSteradians[loadedCell] / totalSolidAngle;

    // Carbonate platform load (h_CaCO3 = 2,000 m).
    constexpr double carbonateThicknessMeters = 2'000.0;
    const double carbonateRockMassKilograms =
        carbonateThicknessMeters * cellArea * planetColumns::carbonateRockDensityKilogramsPerCubicMeter;
    const double carbonateCarbonDioxideMassKilograms =
        carbonateRockMassKilograms / planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
    auto carbonateAiry = airyBase;
    carbonateAiry.crustCarbonateCarbonDioxideMassKilograms[loadedCell] = carbonateCarbonDioxideMassKilograms;
    planetColumns::computeColumnIsostasy(carbonateAiry, &workQueue);
    const double expectedCarbonateAiryDelta =
        -(planetColumns::carbonateRockDensityKilogramsPerCubicMeter / referenceMantleDensity) *
        carbonateThicknessMeters * (1.0 - cellSolidAngleShare);
    const double observedCarbonateAiryDelta =
        carbonateAiry.elevationMeters[loadedCell] - airyBase.elevationMeters[loadedCell];
    auto carbonateAiryFlexure = columnFlexure::evolveColumnFlexure(
        carbonateAiry,
        time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0}, .durationSeconds = time::ExactSeconds{0}}, {},
        &workQueue);
    const double observedCarbonateZeroRigidityFlexureDelta =
        carbonateAiry.elevationMeters[loadedCell] - airyBase.elevationMeters[loadedCell];

    // Continental ice-sheet load (h_ice = 3,000 m).
    constexpr double continentalIceThicknessMeters = 3'000.0;
    const double continentalIceMassKilograms =
        continentalIceThicknessMeters * cellArea * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter;
    auto iceAiry = airyBase;
    iceAiry.surfaceIceMassKilograms[loadedCell] = continentalIceMassKilograms;
    iceAiry.surfaceIceFraction[loadedCell] = 1.0;
    planetColumns::computeColumnIsostasy(iceAiry, &workQueue);
    const double expectedIceAiryDelta =
        -(columnHydrosphere::seaIceDensityKilogramsPerCubicMeter / referenceMantleDensity) *
        continentalIceThicknessMeters * (1.0 - cellSolidAngleShare);
    const double observedIceAiryDelta = iceAiry.elevationMeters[loadedCell] - airyBase.elevationMeters[loadedCell];
    auto iceAiryFlexure = columnFlexure::evolveColumnFlexure(
        iceAiry,
        time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0}, .durationSeconds = time::ExactSeconds{0}}, {},
        &workQueue);
    const double observedIceZeroRigidityFlexureDelta =
        iceAiry.elevationMeters[loadedCell] - airyBase.elevationMeters[loadedCell];

    requireSimulationCondition(failures, carbonateAiryFlexure.has_value() && iceAiryFlexure.has_value(),
                               "Zero-rigidity Airy flexure succeeds for carbonate and continental ice loads");
    requireSimulationNear(failures, "Carbonate Airy isostasy matches -(rho_CaCO3 / rho_m) * h_CaCO3",
                          observedCarbonateAiryDelta, expectedCarbonateAiryDelta, 1.0e-9, "m");
    requireSimulationNear(failures, "Carbonate flexure T_e->0 limit matches exact Airy depression",
                          observedCarbonateZeroRigidityFlexureDelta, expectedCarbonateAiryDelta, 1.0e-9, "m");
    requireSimulationNear(failures, "Continental ice Airy isostasy matches -(rho_ice / rho_m) * h_ice",
                          observedIceAiryDelta, expectedIceAiryDelta, 1.0e-9, "m");
    requireSimulationNear(failures, "Continental ice flexure T_e->0 limit matches exact Airy depression",
                          observedIceZeroRigidityFlexureDelta, expectedIceAiryDelta, 1.0e-9, "m");

    // 3b. Rigid lithosphere (T_e ~ 80 km, alpha ~ 152 km) on a flexure-resolving Earth L6 grid (dx ~ 111 km < alpha)
    //     flexurally supports narrow carbonate platforms and 3 km continental ice sheets with regional GIA moats.
    planetColumns::PlanetParameters regionalFlexureParameters{};
    regionalFlexureParameters.seed = 42U;
    regionalFlexureParameters.subdivisionLevel = 6U;
    regionalFlexureParameters.initialPotentialTemperatureKelvin = 1'600.0;
    regionalFlexureParameters.enableAtmosphere = false;
    regionalFlexureParameters.enableBolideBombardment = false;
    auto regionalBuilt = planetEvolution::initializePlanetColumns(regionalFlexureParameters);
    requireSimulationCondition(failures, regionalBuilt.has_value(), "Regional flexure-resolving fixture initializes");
    if (!regionalBuilt) {
        return;
    }
    auto rigidBase = *regionalBuilt;
    const auto& regionalGrid = *rigidBase.grid;
    const std::uint32_t regionalCellCount = rigidBase.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < regionalCellCount; ++cellIndex) {
        rockCycle::configureColumnCrustAndThermalState(rigidBase, cellIndex, 7'000.0, 0.0, 340.0, 255.0);
        rigidBase.mantleTemperatureKelvin[cellIndex] = 1'600.0;
        rigidBase.lithosphereThicknessMeters[cellIndex] = 240'000.0;
        rigidBase.cratonicKeelThicknessMeters[cellIndex] = 0.0;
        rigidBase.waterMassKilograms[cellIndex] = 0.0;
        rigidBase.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] = 7'000.0 * referenceBasaltDensity;
    }
    planetColumns::computeColumnIsostasy(rigidBase, &workQueue);

    const double regionalArea = regionalGrid.cellAreasSquareMeters[loadedCell];
    const double regionalSolidAngleShare = regionalGrid.cellSolidAnglesSteradians[loadedCell] / totalSolidAngle;
    const double regionalCarbonateCarbonDioxideMass =
        (carbonateThicknessMeters * regionalArea * planetColumns::carbonateRockDensityKilogramsPerCubicMeter) /
        planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
    const double regionalIceMass =
        continentalIceThicknessMeters * regionalArea * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter;
    const double expectedRegionalCarbonateAiry =
        -(planetColumns::carbonateRockDensityKilogramsPerCubicMeter / referenceMantleDensity) *
        carbonateThicknessMeters * (1.0 - regionalSolidAngleShare);
    const double expectedRegionalIceAiry =
        -(columnHydrosphere::seaIceDensityKilogramsPerCubicMeter / referenceMantleDensity) *
        continentalIceThicknessMeters * (1.0 - regionalSolidAngleShare);

    auto rigidCarbonate = rigidBase;
    rigidCarbonate.crustCarbonateCarbonDioxideMassKilograms[loadedCell] = regionalCarbonateCarbonDioxideMass;
    planetColumns::computeColumnIsostasy(rigidCarbonate, &workQueue);
    auto rigidCarbonateFlexure = columnFlexure::evolveColumnFlexure(
        rigidCarbonate,
        time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0}, .durationSeconds = time::ExactSeconds{0}}, {},
        &workQueue);

    auto rigidIce = rigidBase;
    rigidIce.surfaceIceMassKilograms[loadedCell] = regionalIceMass;
    rigidIce.surfaceIceFraction[loadedCell] = 1.0;
    planetColumns::computeColumnIsostasy(rigidIce, &workQueue);
    auto rigidIceFlexure = columnFlexure::evolveColumnFlexure(
        rigidIce,
        time::PhysicalInterval{.beginSeconds = time::ExactSeconds{0}, .durationSeconds = time::ExactSeconds{0}}, {},
        &workQueue);

    const double rigidCarbonateDelta =
        rigidCarbonate.elevationMeters[loadedCell] - rigidBase.elevationMeters[loadedCell];
    const double rigidIceDelta = rigidIce.elevationMeters[loadedCell] - rigidBase.elevationMeters[loadedCell];
    const std::uint32_t adjacentNeighbor = regionalGrid.cellNeighborIndices[loadedCell][0U];
    const double iceNeighborMoatDepression =
        rigidIce.elevationMeters[adjacentNeighbor] - rigidBase.elevationMeters[adjacentNeighbor];
    if (currentTest.verbose) {
        std::printf("  [Carb+Ice Flexure] dx=%.1f km Te=%.1f km iters=%u carbAiry=%.1f m carbRigid=%.1f m | "
                    "iceAiry=%.1f m iceRigid=%.1f m iceNeighborMoat=%.1f m\n",
                    std::sqrt(regionalArea) * 1.0e-3,
                    rigidCarbonateFlexure ? (rigidCarbonateFlexure->maximumEffectiveElasticThicknessMeters * 1.0e-3)
                                          : 0.0,
                    rigidCarbonateFlexure ? rigidCarbonateFlexure->solverIterations : 0U, expectedRegionalCarbonateAiry,
                    rigidCarbonateDelta, expectedRegionalIceAiry, rigidIceDelta, iceNeighborMoatDepression);
    }
    requireSimulationCondition(
        failures,
        rigidCarbonateFlexure.has_value() && rigidIceFlexure.has_value() && rigidCarbonateDelta < -50.0 &&
            std::abs(rigidCarbonateDelta) < 0.70 * std::abs(expectedRegionalCarbonateAiry) && rigidIceDelta < -50.0 &&
            std::abs(rigidIceDelta) < 0.70 * std::abs(expectedRegionalIceAiry) && iceNeighborMoatDepression < -20.0,
        "Rigid lithosphere flexurally supports narrow carbonate platforms and 3 km ice sheets with regional GIA moats");
}

void checkVolatileSubductionRegassingAndCarbonateAnchorFix(int& failures, core::WorkQueue& workQueue) {
    // 4a. Active subduction regasses nonzero H2O and N2 into mantle with exact planetary conservation; dry world = 0.
    auto built = rockCycle::buildBaseRockCyclePlanet(2U, 288.0, true);
    requireSimulationCondition(failures, built.has_value(), "Volatile subduction test planet initializes");
    if (!built) {
        return;
    }
    auto wetPlanet = *built;
    const auto& grid = *wetPlanet.grid;
    const std::uint32_t cellCount = wetPlanet.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        rockCycle::configureColumnCrustAndThermalState(wetPlanet, cellIndex, 7'000.0, 0.0, 390.0, 288.0);
        wetPlanet.mantleTemperatureKelvin[cellIndex] = 1'600.0;
        wetPlanet.mantleInternalEnergyJoules[cellIndex] =
            wetPlanet.mantleMassKilograms[cellIndex] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1'600.0);
        wetPlanet.waterMassKilograms[cellIndex] = 2'500.0 * area * referenceWaterDensity;
    }
    planetColumns::computeColumnIsostasy(wetPlanet, &workQueue);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(wetPlanet, 50.0, 80'000.0, 288.0);
    wetPlanet.atmosphere.mantleWaterMassKilograms = 5.0e20;
    wetPlanet.atmosphere.mantleNitrogenMassKilograms = 5.0e17;
    synchronizeVolatileEnergyAndAtmosphere(wetPlanet, &workQueue);

    const auto beforeSubduction = wetPlanet;
    const columnAtmosphere::VolcanicAtmosphereForcing subductionOnlyForcing{
        .ridgeBasaltEmplacedKilograms = 0.0,
        .decompressionMeltEmplacedKilograms = 0.0,
        .arcFelsicProducedKilograms = 0.0,
        .subductedBasaltRecycledKilograms = 6.0e19, // 1 Myr modern subduction flux.
    };
    const time::PhysicalInterval oneMillionYearInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    auto wetResult = columnAtmosphere::evolveColumnAtmosphere(wetPlanet, oneMillionYearInterval, subductionOnlyForcing,
                                                              {}, &workQueue, true);
    const auto wetVerified = planetColumns::verifyPlanetColumnStep(beforeSubduction, wetPlanet, &workQueue);
    const double mantleWaterGain =
        wetPlanet.atmosphere.mantleWaterMassKilograms - beforeSubduction.atmosphere.mantleWaterMassKilograms;
    const double mantleNitrogenGain =
        wetPlanet.atmosphere.mantleNitrogenMassKilograms - beforeSubduction.atmosphere.mantleNitrogenMassKilograms;

    // Dry oceanless control must regas exact 0.0 H2O and 0.0 N2.
    auto dryPlanet = beforeSubduction;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        dryPlanet.waterMassKilograms[cellIndex] = 0.0;
    }
    dryPlanet.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    dryPlanet.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    planetColumns::computeColumnIsostasy(dryPlanet, &workQueue);
    synchronizeVolatileEnergyAndAtmosphere(dryPlanet, &workQueue);
    auto dryResult = columnAtmosphere::evolveColumnAtmosphere(dryPlanet, oneMillionYearInterval, subductionOnlyForcing,
                                                              {}, &workQueue, true);
    if (currentTest.verbose) {
        std::printf("  [H2O+N2 Subduction] regassedH2O=%.3e kg (dMantle=%.3e) regassedN2=%.3e kg (dMantle=%.3e) "
                    "dryH2O=%.2e dryN2=%.2e\n",
                    wetResult ? wetResult->subductedWaterRegassedMassKilograms : 0.0, mantleWaterGain,
                    wetResult ? wetResult->subductedNitrogenRegassedMassKilograms : 0.0, mantleNitrogenGain,
                    dryResult ? dryResult->subductedWaterRegassedMassKilograms : -1.0,
                    dryResult ? dryResult->subductedNitrogenRegassedMassKilograms : -1.0);
    }
    requireSimulationCondition(
        failures,
        wetResult.has_value() && wetVerified.has_value() && dryResult.has_value() &&
            wetResult->subductedWaterRegassedMassKilograms > 1.0e16 &&
            std::abs(mantleWaterGain - wetResult->subductedWaterRegassedMassKilograms) <=
                1.0e-12 * wetResult->subductedWaterRegassedMassKilograms &&
            wetResult->subductedNitrogenRegassedMassKilograms > 1.0e13 &&
            std::abs(mantleNitrogenGain - wetResult->subductedNitrogenRegassedMassKilograms) <=
                1.0e-12 * wetResult->subductedNitrogenRegassedMassKilograms &&
            dryResult->subductedWaterRegassedMassKilograms == 0.0 &&
            dryResult->subductedNitrogenRegassedMassKilograms == 0.0,
        "Active subduction regasses nonzero H2O and N2 into mantle with exact planetary conservation (0 on dry world)");

    // 4b. Spatial carbonate subduction withdrawal pulls strictly from active subducting cells with zero single-anchor
    //     dumping onto non-subducting continental platforms.
    auto carbonatePlanet = *built;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        carbonatePlanet.crustCarbonateCarbonDioxideMassKilograms[cellIndex] = 0.0;
        carbonatePlanet.biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] = 0.0;
        carbonatePlanet.slabPullForceNewtonsPerMeter[cellIndex] = 0.0;
        carbonatePlanet.slabPullLoadKilogramsPerSquareMeter[cellIndex] = 0.0;
    }
    const std::uint32_t continentalAnchorCell = 0U;
    rockCycle::configureColumnCrustAndThermalState(carbonatePlanet, continentalAnchorCell, 7'000.0, 35'000.0, 400.0,
                                                   288.0);
    carbonatePlanet.waterMassKilograms[continentalAnchorCell] = 0.0;
    constexpr double anchorInitialCarbonate = 1.0e19;
    carbonatePlanet.crustCarbonateCarbonDioxideMassKilograms[continentalAnchorCell] = anchorInitialCarbonate;

    constexpr std::uint32_t subductingCellCount = 10U;
    constexpr double perSubductingCellCarbonate = 1.0e17;
    for (std::uint32_t offset = 1U; offset <= subductingCellCount; ++offset) {
        carbonatePlanet.waterMassKilograms[offset] =
            2'000.0 * grid.cellAreasSquareMeters[offset] * referenceWaterDensity;
        carbonatePlanet.felsicThicknessMeters[offset] = 0.0;
        carbonatePlanet.slabPullForceNewtonsPerMeter[offset] = 2.0e12;
        carbonatePlanet.slabPullLoadKilogramsPerSquareMeter[offset] = 1.0e6;
        carbonatePlanet.crustCarbonateCarbonDioxideMassKilograms[offset] = perSubductingCellCarbonate;
    }
    const double initialTotalCarbonate =
        anchorInitialCarbonate + static_cast<double>(subductingCellCount) * perSubductingCellCarbonate;
    constexpr double withdrawnSubductionCarbonate = 6.0e17;
    carbonatePlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms =
        initialTotalCarbonate - withdrawnSubductionCarbonate;

    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(carbonatePlanet, 0.0, withdrawnSubductionCarbonate, 0.0,
                                                                &workQueue);
    const double finalSpatialSum =
        rockCycle::sumVectorCompensated(carbonatePlanet.crustCarbonateCarbonDioxideMassKilograms);
    const double anchorDelta = std::abs(
        carbonatePlanet.crustCarbonateCarbonDioxideMassKilograms[continentalAnchorCell] - anchorInitialCarbonate);
    double subductingCellsRemainingSum = 0.0;
    for (std::uint32_t offset = 1U; offset <= subductingCellCount; ++offset) {
        subductingCellsRemainingSum += carbonatePlanet.crustCarbonateCarbonDioxideMassKilograms[offset];
    }
    const double expectedSubductingRemaining =
        static_cast<double>(subductingCellCount) * perSubductingCellCarbonate - withdrawnSubductionCarbonate;
    const double closureRelativeError =
        std::abs(finalSpatialSum - carbonatePlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms) /
        carbonatePlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms;
    requireSimulationCondition(
        failures,
        anchorDelta < 1.0e-12 * anchorInitialCarbonate &&
            std::abs(subductingCellsRemainingSum - expectedSubductingRemaining) <
                1.0e-11 * expectedSubductingRemaining &&
            closureRelativeError < 1.0e-13,
        "Spatial carbonate subduction withdrawal pulls proportionally from actual subducting cells without single-"
        "anchor-cell dumping");
}

void checkSubmarineFlexureTrenchGuardsAndSolverRejection(int& failures, core::WorkQueue& workQueue) {
    // 5a. Submarine flexure uses (rho_m - rho_w) * g restoring stiffness, avoids 1.435x Hydrosphere #2 amplification,
    //     and flexurally supports narrow water loads over rigid plates while reducing to Airy at T_e -> 0.
    auto built = rockCycle::buildBaseRockCyclePlanet(4U, 275.0, false);
    requireSimulationCondition(failures, built.has_value(), "Submarine flexure test planet initializes");
    if (!built) {
        return;
    }
    const auto& grid = *built->grid;
    const std::uint32_t cellCount = built->columnCount();
    const time::PhysicalInterval zeroInterval{.beginSeconds = time::ExactSeconds{0},
                                              .durationSeconds = time::ExactSeconds{0}};

    // Exact T_e -> 0 ratio check: submerged trench deflection / dry trench deflection == rho_m / (rho_m - rho_w).
    auto dryZeroRigidity = *built;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        rockCycle::configureColumnCrustAndThermalState(dryZeroRigidity, cellIndex, 7'000.0, 0.0, 900.0, 800.0);
        dryZeroRigidity.surfaceLiquidFraction[cellIndex] = 0.85;
        dryZeroRigidity.waterMassKilograms[cellIndex] = 0.0;
        dryZeroRigidity.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] = 7'000.0 * referenceBasaltDensity;
    }
    dryZeroRigidity.slabPullForceNewtonsPerMeter[0U] = 3.0e12;
    auto wetZeroRigidity = dryZeroRigidity;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        wetZeroRigidity.waterMassKilograms[cellIndex] =
            4'000.0 * grid.cellAreasSquareMeters[cellIndex] * referenceWaterDensity;
    }
    planetColumns::computeColumnIsostasy(dryZeroRigidity, &workQueue);
    planetColumns::computeColumnIsostasy(wetZeroRigidity, &workQueue);
    auto dryZeroFlexure = columnFlexure::evolveColumnFlexure(dryZeroRigidity, zeroInterval, {}, &workQueue);
    auto wetZeroFlexure = columnFlexure::evolveColumnFlexure(wetZeroRigidity, zeroInterval, {}, &workQueue);
    const double expectedSubmarineStiffnessRatio =
        referenceMantleDensity / (referenceMantleDensity - referenceWaterDensity);
    const double observedSubmarineStiffnessRatio =
        wetZeroRigidity.flexuralDeflectionMeters[0U] / dryZeroRigidity.flexuralDeflectionMeters[0U];
    requireSimulationCondition(failures, dryZeroFlexure.has_value() && wetZeroFlexure.has_value(),
                               "Submarine vs dry T_e->0 trench flexure solves succeed");
    requireSimulationNear(failures, "Submarine restoring stiffness ratio matches rho_m / (rho_m - rho_w)",
                          observedSubmarineStiffnessRatio, expectedSubmarineStiffnessRatio, 1.0e-10, "dimensionless");

    // Rigid elastic oceanic trench + Hydrosphere #2 (applyCoupledWaterLoadIsostasy = false) idempotency check.
    auto submarineTrench = *built;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        rockCycle::configureColumnCrustAndThermalState(submarineTrench, cellIndex, 7'000.0, 0.0, 360.0, 275.0);
        submarineTrench.mantleTemperatureKelvin[cellIndex] = 1'600.0;
        submarineTrench.lithosphereThicknessMeters[cellIndex] = 90'000.0;
        submarineTrench.waterMassKilograms[cellIndex] =
            4'000.0 * grid.cellAreasSquareMeters[cellIndex] * referenceWaterDensity;
        submarineTrench.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] = 7'000.0 * referenceBasaltDensity;
    }
    std::uint32_t sampleTrenchCell = cellCount;
    for (const auto& edge : grid.edges) {
        const double firstY = grid.cellDirections[edge.firstCellIndex].coordinateY;
        const double secondY = grid.cellDirections[edge.secondCellIndex].coordinateY;
        if ((firstY >= 0.0) != (secondY >= 0.0)) {
            const std::uint32_t northCell = firstY >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            if (grid.cellDirections[northCell].coordinateX > 0.55) {
                submarineTrench.brittleDamage[northCell] = 0.95;
                submarineTrench.slabPullForceNewtonsPerMeter[northCell] = 2.5e12;
                submarineTrench.slabPullDirectionNorth[northCell] = 1.0;
                if (sampleTrenchCell == cellCount) {
                    sampleTrenchCell = northCell;
                }
            }
        }
    }
    planetColumns::computeColumnIsostasy(submarineTrench, &workQueue);
    auto firstTrenchFlexure = columnFlexure::evolveColumnFlexure(submarineTrench, zeroInterval, {}, &workQueue);
    const std::vector<double> elevationAfterFirstFlexure = submarineTrench.elevationMeters;
    const std::vector<double> deflectionAfterFirstFlexure = submarineTrench.flexuralDeflectionMeters;
    auto postFlexureHydrosphere = columnHydrosphere::evolveColumnHydrosphere(
        submarineTrench, zeroInterval, {}, &workQueue, false, nullptr, nullptr, nullptr, 0.0, false);
    const bool zeroAiryAmplificationOnHydrosphereTwo =
        rockCycle::bitwiseDoubleVectorsEqual(submarineTrench.elevationMeters, elevationAfterFirstFlexure) &&
        rockCycle::bitwiseDoubleVectorsEqual(submarineTrench.flexuralDeflectionMeters, deflectionAfterFirstFlexure);

    // Second isostasy refresh + flexure pass must be a stable fixed point (no runaway 1.435x trench deepening).
    planetColumns::refreshColumnIsostasyPreservingFlexure(submarineTrench, &workQueue);
    auto secondTrenchFlexure = columnFlexure::evolveColumnFlexure(submarineTrench, zeroInterval, {}, &workQueue);
    const double fixedPointTrenchDriftMeters = std::abs(submarineTrench.flexuralDeflectionMeters[sampleTrenchCell] -
                                                        deflectionAfterFirstFlexure[sampleTrenchCell]);
    requireSimulationCondition(
        failures,
        firstTrenchFlexure.has_value() && postFlexureHydrosphere.has_value() && secondTrenchFlexure.has_value() &&
            sampleTrenchCell < cellCount && deflectionAfterFirstFlexure[sampleTrenchCell] < -300.0 &&
            zeroAiryAmplificationOnHydrosphereTwo &&
            fixedPointTrenchDriftMeters < 0.02 * std::abs(deflectionAfterFirstFlexure[sampleTrenchCell]),
        "Submarine flexed trench has zero Hydrosphere #2 1.435x Airy amplification and holds a clean fixed point");

    // Narrow water load over rigid lithosphere (Earth L6 grid dx ~ 111 km < alpha ~ 152 km) is flexurally supported
    // (< 70% of local Airy depression), while T_e -> 0 reduces to exact Airy.
    planetColumns::PlanetParameters rigidLakeParameters{};
    rigidLakeParameters.seed = 42U;
    rigidLakeParameters.subdivisionLevel = 6U;
    rigidLakeParameters.initialPotentialTemperatureKelvin = 1'600.0;
    rigidLakeParameters.enableAtmosphere = false;
    rigidLakeParameters.enableBolideBombardment = false;
    auto rigidLakeBuilt = planetEvolution::initializePlanetColumns(rigidLakeParameters);
    requireSimulationCondition(failures, rigidLakeBuilt.has_value(), "Rigid lake flexure fixture initializes");
    if (!rigidLakeBuilt) {
        return;
    }
    auto rigidLakePlanet = *rigidLakeBuilt;
    const auto& rigidLakeGrid = *rigidLakePlanet.grid;
    for (std::uint32_t cellIndex = 0U; cellIndex < rigidLakePlanet.columnCount(); ++cellIndex) {
        rockCycle::configureColumnCrustAndThermalState(rigidLakePlanet, cellIndex, 7'000.0, 0.0, 340.0, 255.0);
        rigidLakePlanet.mantleTemperatureKelvin[cellIndex] = 1'600.0;
        rigidLakePlanet.lithosphereThicknessMeters[cellIndex] = 240'000.0;
        rigidLakePlanet.cratonicKeelThicknessMeters[cellIndex] = 0.0;
        rigidLakePlanet.waterMassKilograms[cellIndex] = 0.0;
        rigidLakePlanet.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] = 7'000.0 * referenceBasaltDensity;
    }
    planetColumns::computeColumnIsostasy(rigidLakePlanet, &workQueue);
    const double dryBaseElevation = rigidLakePlanet.elevationMeters[0U];
    constexpr double narrowLakeDepthMeters = 2'000.0;
    rigidLakePlanet.waterMassKilograms[0U] =
        narrowLakeDepthMeters * rigidLakeGrid.cellAreasSquareMeters[0U] * referenceWaterDensity;
    planetColumns::computeColumnIsostasy(rigidLakePlanet, &workQueue);
    const double pureAiryLakeDepression = rigidLakePlanet.elevationMeters[0U] - dryBaseElevation;
    auto rigidLakeFlexure = columnFlexure::evolveColumnFlexure(rigidLakePlanet, zeroInterval, {}, &workQueue);
    const double rigidFlexedLakeDepression = rigidLakePlanet.elevationMeters[0U] - dryBaseElevation;
    if (currentTest.verbose) {
        std::printf("  [Rigid Lake Flexure] airy=%.1f m flexed=%.1f m ratio=%.2f\n", pureAiryLakeDepression,
                    rigidFlexedLakeDepression,
                    std::abs(rigidFlexedLakeDepression) / std::max(std::abs(pureAiryLakeDepression), 1.0));
    }
    requireSimulationCondition(
        failures,
        rigidLakeFlexure.has_value() && pureAiryLakeDepression < -500.0 && rigidFlexedLakeDepression < -50.0 &&
            std::abs(rigidFlexedLakeDepression) < 0.70 * std::abs(pureAiryLakeDepression),
        "Narrow ocean/lake water load over rigid lithosphere is flexurally supported rather than locally Airy-sunk");

    // 5b. Grazing-stencil trench variance guard (no 500x dipole spike) and multi-row parallel trench guard.
    auto trenchFixture = *built;
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const double gravity = trenchFixture.parameters.surfaceGravityMetersPerSecondSquared;
    const double planetRadius = grid.planetRadiusMeters;
    const std::uint32_t trenchCell = 10U;
    const std::uint32_t grazingNeighbor = grid.cellNeighborIndices[trenchCell][0U];
    const core::Vector3Double trenchDirection = grid.cellDirections[trenchCell];
    const core::Vector3Double neighborChord =
        core::subtractVectors(grid.cellDirections[grazingNeighbor], trenchDirection);
    const double chordEast = core::computeDotProduct(neighborChord, grid.cellEastTangents[trenchCell]);
    const double chordNorth = core::computeDotProduct(neighborChord, grid.cellNorthTangents[trenchCell]);
    const double chordLength = std::hypot(chordEast, chordNorth);
    // Point seaward direction nearly orthogonal to neighborChord (tiny grazing projection ~ 2e-3) while suppressing
    // every other neighbor via thick continental felsic crust so Var(s) ~ 1e-5 * sigma_M^2 (the old 500x spike regime).
    const double unitChordEast = chordEast / std::max(chordLength, 1.0e-12);
    const double unitChordNorth = chordNorth / std::max(chordLength, 1.0e-12);
    const double seawardEast = -unitChordNorth + 2.0e-3 * unitChordEast;
    const double seawardNorth = unitChordEast + 2.0e-3 * unitChordNorth;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        trenchFixture.waterMassKilograms[cellIndex] = 0.0;
        trenchFixture.felsicThicknessMeters[cellIndex] =
            (cellIndex == trenchCell || cellIndex == grazingNeighbor) ? 0.0 : 500'000.0;
        trenchFixture.slabPullForceNewtonsPerMeter[cellIndex] = 0.0;
    }
    const double slabForce = 2.0e12;
    trenchFixture.slabPullForceNewtonsPerMeter[trenchCell] = slabForce;
    trenchFixture.slabPullDirectionEast[trenchCell] = -seawardEast;
    trenchFixture.slabPullDirectionNorth[trenchCell] = -seawardNorth;

    columnFlexure::TrenchFlexuralLoadWorkspace trenchWorkspace{};
    std::vector<double> grazingForce(cellCount, 0.0);
    constexpr double elasticThicknessMeters = 35'000.0;
    columnFlexure::accumulateResolutionIndependentTrenchLoad(trenchFixture, grid, *compactGeometry, trenchCell,
                                                             elasticThicknessMeters, gravity, planetRadius,
                                                             trenchWorkspace, grazingForce);
    const double cellWidth = std::sqrt(grid.cellAreasSquareMeters[trenchCell]);
    const double expectedShear = columnFlexure::trenchVerticalToHorizontalSlabForceRatio * slabForce * cellWidth;
    double totalGrazingForce = 0.0;
    double maximumCellForceMagnitude = 0.0;
    for (const double force : grazingForce) {
        totalGrazingForce += force;
        maximumCellForceMagnitude = std::max(maximumCellForceMagnitude, std::abs(force));
    }
    // Without the variance floor, grazingForce peaks at > 100x expectedShear; bounded floor keeps it < 6x
    // expectedShear.
    requireSimulationNear(failures, "Grazing-stencil trench load still conserves exact total shear force",
                          totalGrazingForce, expectedShear, 1.0e-11 * expectedShear, "N");
    requireSimulationCondition(failures, maximumCellForceMagnitude < 6.0 * expectedShear,
                               "Grazing-stencil trench dipole force is strictly bounded (eliminating 500x spike)");

    // Multi-row parallel trench deduplication: 2-row cross-strike trench avoids 2x shear over-stacking.
    auto multiRowFixture = *built;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        multiRowFixture.felsicThicknessMeters[cellIndex] = 0.0;
        multiRowFixture.waterMassKilograms[cellIndex] = 0.0;
        multiRowFixture.slabPullForceNewtonsPerMeter[cellIndex] = 0.0;
    }
    const std::uint32_t secondRowCell = grid.cellNeighborIndices[trenchCell][0U];
    multiRowFixture.slabPullForceNewtonsPerMeter[trenchCell] = slabForce;
    multiRowFixture.slabPullDirectionEast[trenchCell] = unitChordEast;
    multiRowFixture.slabPullDirectionNorth[trenchCell] = unitChordNorth;
    std::vector<double> singleRowForce(cellCount, 0.0);
    columnFlexure::accumulateResolutionIndependentTrenchLoad(multiRowFixture, grid, *compactGeometry, trenchCell,
                                                             elasticThicknessMeters, gravity, planetRadius,
                                                             trenchWorkspace, singleRowForce);
    double singleRowTotalForce = 0.0;
    for (const double force : singleRowForce) {
        singleRowTotalForce += force;
    }

    multiRowFixture.slabPullForceNewtonsPerMeter[secondRowCell] = slabForce;
    multiRowFixture.slabPullDirectionEast[secondRowCell] = unitChordEast;
    multiRowFixture.slabPullDirectionNorth[secondRowCell] = unitChordNorth;
    std::vector<double> doubleRowForce(cellCount, 0.0);
    columnFlexure::accumulateResolutionIndependentTrenchLoad(multiRowFixture, grid, *compactGeometry, trenchCell,
                                                             elasticThicknessMeters, gravity, planetRadius,
                                                             trenchWorkspace, doubleRowForce);
    columnFlexure::accumulateResolutionIndependentTrenchLoad(multiRowFixture, grid, *compactGeometry, secondRowCell,
                                                             elasticThicknessMeters, gravity, planetRadius,
                                                             trenchWorkspace, doubleRowForce);
    double doubleRowTotalForce = 0.0;
    for (const double force : doubleRowForce) {
        doubleRowTotalForce += force;
    }
    const double multiRowStackingRatio = doubleRowTotalForce / std::max(singleRowTotalForce, 1.0);
    if (currentTest.verbose) {
        std::printf("  [Trench Guards] grazingMax/shear=%.2fx multiRowStackingRatio=%.2fx\n",
                    maximumCellForceMagnitude / std::max(expectedShear, 1.0), multiRowStackingRatio);
    }
    requireSimulationCondition(failures, multiRowStackingRatio > 0.85 && multiRowStackingRatio < 1.35,
                               "Multi-row parallel trench deduplication prevents 2x cross-strike shear over-stacking");

    // 5c. Non-converged flexure PCG solve returns std::unexpected cleanly without mutating columns.
    auto solverRejectPlanet = rigidLakePlanet;
    const auto snapshotElevation = solverRejectPlanet.elevationMeters;
    const auto snapshotDeflection = solverRejectPlanet.flexuralDeflectionMeters;
    const auto snapshotRelaxed = solverRejectPlanet.relaxedCrustalMassPerAreaKilogramsPerSquareMeter;
    const time::PhysicalInterval positiveInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    auto rejected = columnFlexure::evolveColumnFlexure(solverRejectPlanet, positiveInterval, {}, &workQueue, {}, 1U);
    const bool stateUnmutated =
        rockCycle::bitwiseDoubleVectorsEqual(solverRejectPlanet.elevationMeters, snapshotElevation) &&
        rockCycle::bitwiseDoubleVectorsEqual(solverRejectPlanet.flexuralDeflectionMeters, snapshotDeflection) &&
        rockCycle::bitwiseDoubleVectorsEqual(solverRejectPlanet.relaxedCrustalMassPerAreaKilogramsPerSquareMeter,
                                             snapshotRelaxed);
    requireSimulationCondition(failures, !rejected.has_value() && stateUnmutated,
                               "Non-converged flexure PCG solve is rejected cleanly without mutating PlanetColumns");
}

void checkShortStepEnergyCheckAndBitwiseDeterminism(int& failures, core::WorkQueue& workQueue) {
    // 6a. Genuine 10 s DayTime step passes tightened VerifyPlanetColumnStep while injected 1e15 J leaks into crust,
    //     mantle, or volatile reservoirs are all caught and rejected (closing the old 1.9e18 J blind spot).
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 288.0, true);
    requireSimulationCondition(failures, built.has_value(), "Short-step energy check planet initializes");
    if (!built) {
        return;
    }
    auto columns = *built;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isLand = direction.coordinateX > 0.35;
        rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, isLand ? 28'000.0 : 0.0, 410.0,
                                                       direction.coordinateY > 0.65 ? 255.0 : 288.0);
        columns.waterMassKilograms[cellIndex] = isLand ? 0.0 : (2'500.0 * area * referenceWaterDensity);
    }
    planetColumns::computeColumnIsostasy(columns, &workQueue);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(columns, 40.0, 100'000.0, 286.0);
    synchronizeVolatileEnergyAndAtmosphere(columns, &workQueue);

    const time::PhysicalInterval tenSecondInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4'500.0e6 * chronology::secondsPerJulianYear)},
        .durationSeconds = time::ExactSeconds{10},
    };
    auto singleTenSecond = planetEvolution::advancePlanetColumns(
        columns, tenSecondInterval,
        planetEvolution::PlanetStepInputs{.workQueue = nullptr, .enableSurfaceErosion = false});
    auto parallelTenSecond = planetEvolution::advancePlanetColumns(
        columns, tenSecondInterval,
        planetEvolution::PlanetStepInputs{.workQueue = &workQueue, .enableSurfaceErosion = false});
    requireSimulationCondition(failures, singleTenSecond.has_value() && parallelTenSecond.has_value(),
                               "Genuine 10 s DayTime step passes tightened VerifyPlanetColumnStep on 1T and 4T");
    if (!singleTenSecond || !parallelTenSecond) {
        return;
    }

    constexpr double injectedLeakJoules = 1.0e15;
    auto crustLeakState = singleTenSecond->columns;
    crustLeakState.crustInternalEnergyJoules[0U] += injectedLeakJoules;
    const auto crustLeakCheck = planetColumns::verifyPlanetColumnStep(columns, crustLeakState, &workQueue);

    auto mantleLeakState = singleTenSecond->columns;
    mantleLeakState.mantleInternalEnergyJoules[0U] += injectedLeakJoules;
    const auto mantleLeakCheck = planetColumns::verifyPlanetColumnStep(columns, mantleLeakState, &workQueue);

    auto volatileLeakState = singleTenSecond->columns;
    volatileLeakState.atmosphere.volatileAndAtmosphereInternalEnergyJoules += injectedLeakJoules;
    const auto volatileLeakCheck = planetColumns::verifyPlanetColumnStep(columns, volatileLeakState, &workQueue);

    const bool tenSecondBitwiseParity =
        rockCycle::bitwiseRockCycleArraysEqual(singleTenSecond->columns, parallelTenSecond->columns) &&
        rockCycle::bitwiseDoubleVectorsEqual(singleTenSecond->columns.waterMassKilograms,
                                             parallelTenSecond->columns.waterMassKilograms) &&
        rockCycle::bitwiseDoubleVectorsEqual(singleTenSecond->columns.surfaceIceMassKilograms,
                                             parallelTenSecond->columns.surfaceIceMassKilograms) &&
        rockCycle::bitwiseDoubleVectorsEqual(singleTenSecond->columns.flexuralDeflectionMeters,
                                             parallelTenSecond->columns.flexuralDeflectionMeters);
    requireSimulationCondition(
        failures,
        !crustLeakCheck.has_value() && !mantleLeakCheck.has_value() && !volatileLeakCheck.has_value() &&
            tenSecondBitwiseParity,
        "Tightened short-step VerifyPlanetColumnStep rejects injected 1e15 J leaks in crust, mantle, and volatile "
        "reservoirs while preserving 1T == 4T bitwise parity");

    // 6b. Full coupled Deep-Time step with sea ice, continental ice sheets, carbonates, subduction, and submarine
    //     flexure preserves exact VerifyPlanetColumnStep conservation and bitwise 1T == 4T determinism.
    const time::PhysicalInterval coupledDeepInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4'500.0e6 * chronology::secondsPerJulianYear)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    auto singleDeep = planetEvolution::advancePlanetColumns(
        columns, coupledDeepInterval,
        planetEvolution::PlanetStepInputs{.workQueue = nullptr, .enableSurfaceErosion = true});
    auto parallelDeep = planetEvolution::advancePlanetColumns(
        columns, coupledDeepInterval,
        planetEvolution::PlanetStepInputs{.workQueue = &workQueue, .enableSurfaceErosion = true});
    requireSimulationCondition(failures, singleDeep.has_value() && parallelDeep.has_value(),
                               "Coupled Deep-Time step with localized latent heat, continental ice, and submarine "
                               "flexure succeeds on 1T and 4T");
    if (!singleDeep || !parallelDeep) {
        return;
    }
    const bool deepBitwiseParity =
        rockCycle::bitwiseRockCycleArraysEqual(singleDeep->columns, parallelDeep->columns) &&
        rockCycle::bitwiseDoubleVectorsEqual(singleDeep->columns.waterMassKilograms,
                                             parallelDeep->columns.waterMassKilograms) &&
        rockCycle::bitwiseDoubleVectorsEqual(singleDeep->columns.surfaceIceMassKilograms,
                                             parallelDeep->columns.surfaceIceMassKilograms) &&
        rockCycle::bitwiseDoubleVectorsEqual(singleDeep->columns.flexuralDeflectionMeters,
                                             parallelDeep->columns.flexuralDeflectionMeters) &&
        singleDeep->columns.atmosphere.mantleWaterMassKilograms ==
            parallelDeep->columns.atmosphere.mantleWaterMassKilograms &&
        singleDeep->columns.atmosphere.mantleNitrogenMassKilograms ==
            parallelDeep->columns.atmosphere.mantleNitrogenMassKilograms;
    requireSimulationCondition(failures, deepBitwiseParity,
                               "Coupled Deep-Time step preserves exact 1T == 4T bitwise determinism across water, ice, "
                               "flexure, carbonates, and mantle volatile reservoirs");
}

} // namespace

int runColumnLatentVolatilesFlexureCoreTests() {
    int failures = 0;
    core::WorkQueue workQueue(4U);
    checkLocalizedSeaIceAndVaporLatentHeat(failures, workQueue);
    checkContinentalIceSheetsEustasyGlacialIsostasyAndBasinConservation(failures, workQueue);
    checkCarbonateAndContinentalIceIsostasyAndFlexure(failures, workQueue);
    checkVolatileSubductionRegassingAndCarbonateAnchorFix(failures, workQueue);
    checkSubmarineFlexureTrenchGuardsAndSolverRejection(failures, workQueue);
    checkShortStepEnergyCheckAndBitwiseDeterminism(failures, workQueue);
    return failures;
}

} // namespace derivean::simulation::test
