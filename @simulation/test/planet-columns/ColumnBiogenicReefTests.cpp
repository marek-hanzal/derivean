// Cohesive biogenic coral-reef calcification, pelagic calcifier CCD gating, Ferrario et al. (2014) coastal wave-power
// attenuation, uplifted fossil limestone preservation, exact sub-partition closure, and 1T==4T parity (680 lines).
#include "planet-columns/ColumnBiogenicReefTests.hpp"

#include "SimulationTestSupport.hpp"
#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-atmosphere/fn/SpatialCrustCarbonateWeights.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-erosion/fn/EvaluateCoastalWaveAbrasion.hpp"
#include "column-erosion/fn/EvaluateSurfaceErosionLaws.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "column-impacts/fn/ColumnImpactExcavation.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "planet-columns/RockCycleTestHelpers.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

void configureOxicCarbonateAtmosphere(planetColumns::PlanetColumns& columns, double carbonDioxidePressurePascals,
                                      double oxygenPressurePascals, double nitrogenPressurePascals,
                                      double surfaceTemperatureKelvin) noexcept {
    const double radius = columns.parameters.referenceRadiusMeters;
    const double surfaceArea = 4.0 * std::numbers::pi * radius * radius;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = (carbonDioxidePressurePascals * surfaceArea) / gravity;
    columns.atmosphere.atmosphericOxygenMassKilograms = (oxygenPressurePascals * surfaceArea) / gravity;
    columns.atmosphere.atmosphericNitrogenMassKilograms = (nitrogenPressurePascals * surfaceArea) / gravity;
    columns.atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
    columns.atmosphere.atmosphericSilicateVaporMassKilograms = 0.0;
    columns.atmosphere.condensedSurfaceWaterMassKilograms = 0.0;
    columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(columns.atmosphere, surfaceTemperatureKelvin,
                                                                     1200.0);
    columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, gravity, surfaceArea, surfaceTemperatureKelvin);
}

[[nodiscard]] bool verifyBiogenicSubPartitionBounds(const planetColumns::PlanetColumns& columns) noexcept {
    const std::size_t cellCount = columns.columnCount();
    if (columns.biogenicCarbonateCarbonDioxideMassKilograms.size() != cellCount ||
        columns.crustCarbonateCarbonDioxideMassKilograms.size() != cellCount) {
        return false;
    }
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const double crustCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[index];
        const double biogenicCarbonate = columns.biogenicCarbonateCarbonDioxideMassKilograms[index];
        const double limit = crustCarbonate + 1.0e-9 * std::max(crustCarbonate, 1.0);
        if (!std::isfinite(biogenicCarbonate) || biogenicCarbonate < 0.0 || biogenicCarbonate > limit) {
            return false;
        }
    }
    return true;
}

void checkLocalBiogenicReefAndFerrarioLaws(int& failures) {
    using namespace columnAtmosphere::detail;
    // 1. Ridgwell & Zeebe (2005) calcite saturation factor Omega_calc(T, P_CO2): thrives < 2,000 Pa, falls under
    //    hyper-CO2 ocean acidification > 5,000 Pa, and increases gently with temperature (retrograde solubility).
    const double modernSaturation = evaluateCalciteSaturationFactor(300.0, 40.0);
    const double moderateGreenhouseSaturation = evaluateCalciteSaturationFactor(300.0, 1'000.0);
    const double acidifiedSaturation = evaluateCalciteSaturationFactor(300.0, 15'000.0);
    const double extremeAcidifiedSaturation = evaluateCalciteSaturationFactor(300.0, 50'000.0);
    const double zeroCarbonDioxideSaturation = evaluateCalciteSaturationFactor(300.0, 0.0);
    const double warmSaturation = evaluateCalciteSaturationFactor(302.0, 2'000.0);
    const double coolSaturation = evaluateCalciteSaturationFactor(275.0, 2'000.0);
    requireSimulationCondition(failures,
                               modernSaturation > 0.90 && moderateGreenhouseSaturation > 0.90 &&
                                   acidifiedSaturation < 0.30 && extremeAcidifiedSaturation < 0.04 &&
                                   zeroCarbonDioxideSaturation == 0.0 && warmSaturation > coolSaturation,
                               "Calcite saturation factor Omega_calc thrives < 2 kPa and drops under hyper-CO2");

    // 2. Kleypas et al. (1999) photic shallow reef weight: peaks on warm clear oxic shelves (0 < d <= 60 m), drops
    //    with depth/mud, and is strictly zero below 288 K, above 312 K, beyond 60 m, under ice, or pre-GOE anoxic.
    const double optimalReef = evaluateBiogenicReefDepositionWeight(12.0, 300.0, 0.0, 0.0, 21'223.0, 400.0);
    const double midDepthReef = evaluateBiogenicReefDepositionWeight(35.0, 300.0, 0.0, 0.0, 21'223.0, 400.0);
    const double muddyReef = evaluateBiogenicReefDepositionWeight(12.0, 300.0, 0.0, 200.0, 21'223.0, 400.0);
    const double deepBelowPhotic = evaluateBiogenicReefDepositionWeight(60.0, 300.0, 0.0, 0.0, 21'223.0, 400.0);
    const double coldPolar = evaluateBiogenicReefDepositionWeight(12.0, 275.0, 0.0, 0.0, 21'223.0, 400.0);
    const double bleachedHot = evaluateBiogenicReefDepositionWeight(12.0, 315.0, 0.0, 0.0, 21'223.0, 400.0);
    const double anoxicOcean = evaluateBiogenicReefDepositionWeight(12.0, 300.0, 0.0, 0.0, 0.0, 400.0);
    const double iceCovered = evaluateBiogenicReefDepositionWeight(12.0, 300.0, 1.0, 0.0, 21'223.0, 400.0);
    const double dryLand = evaluateBiogenicReefDepositionWeight(0.0, 300.0, 0.0, 0.0, 21'223.0, 400.0);
    requireSimulationCondition(failures,
                               optimalReef > 4.0 && midDepthReef > 0.0 && midDepthReef < 0.5 * optimalReef &&
                                   muddyReef < 1.0e-3 * optimalReef && deepBelowPhotic == 0.0 && coldPolar == 0.0 &&
                                   bleachedHot == 0.0 && anoxicOcean == 0.0 && iceCovered == 0.0 && dryLand == 0.0,
                               "Kleypas photic shallow reef weight obeys depth, thermal, turbidity, ice, and O2 gates");

    // 3. Pelagic calcifiers: active above 4,200 m CCD once P_O2 > 500 Pa and T > 277 K; strictly zero below CCD or
    //    on cold 275 K polar shelves or anoxic oceans.
    const double pelagicAboveCompensationDepth =
        evaluateBiogenicPelagicCalcifierWeight(2'000.0, 294.0, 0.0, 21'223.0, 400.0);
    const double pelagicBelowCompensationDepth =
        evaluateBiogenicPelagicCalcifierWeight(4'500.0, 294.0, 0.0, 21'223.0, 400.0);
    const double pelagicColdPolar = evaluateBiogenicPelagicCalcifierWeight(500.0, 275.0, 0.0, 21'223.0, 400.0);
    const double pelagicAnoxic = evaluateBiogenicPelagicCalcifierWeight(2'000.0, 294.0, 0.0, 400.0, 400.0);
    requireSimulationCondition(
        failures,
        pelagicAboveCompensationDepth > 0.15 && pelagicBelowCompensationDepth == 0.0 && pelagicColdPolar == 0.0 &&
            pelagicAnoxic == 0.0,
        "Aerobic pelagic calcifiers operate above 4,200 m CCD and vanish below CCD/polar/anoxic");

    // 4. Ferrario et al. (2014) coastal reef wave-power transmission factor: exact 1.0 without reef or > 40 m depth,
    //    exact 0.20 (80% wave-power attenuation) behind mature shallow reef crests.
    const double bareTransmission = columnErosion::computeCoastalReefWaveTransmissionFactor(20.0, 0.0);
    const double matureReefTransmission = columnErosion::computeCoastalReefWaveTransmissionFactor(20.0, 15.0);
    const double deepReefTransmission = columnErosion::computeCoastalReefWaveTransmissionFactor(45.0, 15.0);
    const double dryTransmission = columnErosion::computeCoastalReefWaveTransmissionFactor(0.0, 15.0);
    requireSimulationNear(failures, "Bare shelf Ferrario reef transmission is exact 1.0", bareTransmission, 1.0,
                          1.0e-15, "");
    requireSimulationNear(failures, "Mature shallow reef attenuates wave power by 80% (0.20 transmission)",
                          matureReefTransmission, 0.20, 1.0e-12, "");
    requireSimulationNear(failures, "Deep (> 40 m) carbonate platform does not break surface waves",
                          deepReefTransmission, 1.0, 1.0e-15, "");
    requireSimulationNear(failures, "Dry column Ferrario transmission is exact 1.0", dryTransmission, 1.0, 1.0e-15, "");
}

void checkSpatialBiogenicCarbonateSelectivityAndZeroControls(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 295.0, true);
    requireSimulationCondition(failures, built.has_value(), "Biogenic reef selectivity planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    columns.parameters.enableBiosphere = true;
    configureOxicCarbonateAtmosphere(columns, 400.0, 21'223.0, 78'000.0, 295.0);

    // Distinct marine and subaerial environments on one planet:
    //   cell 0: clear warm photic shallow tropical reef shelf (15 m, 300 K, 0 m mud)
    //   cell 1: muddy warm shallow river delta (15 m, 300 K, 250 m fine siliciclastic mud)
    //   cell 2: cold polar shelf (20 m, 275 K)
    //   cell 3: deep abyss below 4,200 m CCD (5,000 m, 295 K)
    //   cell 4: open-ocean pelagic plateau above CCD (2,000 m, 294 K)
    //   cell 5: hyperthermal bleaching shallow shelf (15 m, 315 K)
    //   cell 6+: dry subaerial land (water = 0)
    for (std::uint32_t index = 0U; index < cellCount; ++index) {
        columns.waterMassKilograms[index] = 0.0;
        columns.fineSiliciclasticMassKilograms[index] = 0.0;
        columns.surfaceTemperatureKelvin[index] = 295.0;
    }
    columns.waterMassKilograms[0U] = 15.0 * grid.cellAreasSquareMeters[0U] * waterDensity;
    columns.surfaceTemperatureKelvin[0U] = 300.0;

    columns.waterMassKilograms[1U] = 15.0 * grid.cellAreasSquareMeters[1U] * waterDensity;
    columns.surfaceTemperatureKelvin[1U] = 300.0;
    columns.fineSiliciclasticMassKilograms[1U] =
        250.0 * grid.cellAreasSquareMeters[1U] * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;

    columns.waterMassKilograms[2U] = 20.0 * grid.cellAreasSquareMeters[2U] * waterDensity;
    columns.surfaceTemperatureKelvin[2U] = 275.0;

    columns.waterMassKilograms[3U] = 5'000.0 * grid.cellAreasSquareMeters[3U] * waterDensity;
    columns.surfaceTemperatureKelvin[3U] = 295.0;

    columns.waterMassKilograms[4U] = 2'000.0 * grid.cellAreasSquareMeters[4U] * waterDensity;
    columns.surfaceTemperatureKelvin[4U] = 294.0;

    columns.waterMassKilograms[5U] = 15.0 * grid.cellAreasSquareMeters[5U] * waterDensity;
    columns.surfaceTemperatureKelvin[5U] = 315.0;
    planetColumns::seedPlanetStratigraphyFromBulkScalars(columns);

    // 1. Oxic Phanerozoic deposition test.
    auto oxicPlanet = columns;
    constexpr double depositMass = 4.0e18;
    oxicPlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms = depositMass;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(oxicPlanet, depositMass, 0.0, 0.0);

    const double clearReefBiogenic = oxicPlanet.biogenicCarbonateCarbonDioxideMassKilograms[0U];
    const double clearReefTotal = oxicPlanet.crustCarbonateCarbonDioxideMassKilograms[0U];
    const double muddyDeltaBiogenic = oxicPlanet.biogenicCarbonateCarbonDioxideMassKilograms[1U];
    const double coldPolarBiogenic = oxicPlanet.biogenicCarbonateCarbonDioxideMassKilograms[2U];
    const double deepAbyssBiogenic = oxicPlanet.biogenicCarbonateCarbonDioxideMassKilograms[3U];
    const double pelagicPlateauBiogenic = oxicPlanet.biogenicCarbonateCarbonDioxideMassKilograms[4U];
    const double bleachedBiogenic = oxicPlanet.biogenicCarbonateCarbonDioxideMassKilograms[5U];
    const double dryLandBiogenic = oxicPlanet.biogenicCarbonateCarbonDioxideMassKilograms[6U];
    const double totalDeposited = rockCycle::sumVectorCompensated(oxicPlanet.crustCarbonateCarbonDioxideMassKilograms);
    const double closureError = std::abs(totalDeposited - depositMass) / depositMass;

    if (currentTest.verbose) {
        std::printf("  [Reef Selectivity] clear=%.3e (share=%.2f) muddy=%.3e cold=%.1f abyss=%.1f pelagic=%.3e "
                    "bleached=%.1f dry=%.1f closure=%.2e\n",
                    clearReefBiogenic, clearReefTotal > 0.0 ? (clearReefBiogenic / clearReefTotal) : 0.0,
                    muddyDeltaBiogenic, coldPolarBiogenic, deepAbyssBiogenic, pelagicPlateauBiogenic, bleachedBiogenic,
                    dryLandBiogenic, closureError);
    }
    requireSimulationCondition(
        failures,
        verifyBiogenicSubPartitionBounds(oxicPlanet) && closureError < 1.0e-13 && clearReefBiogenic > 1.0e18 &&
            clearReefBiogenic <= clearReefTotal && (clearReefBiogenic / clearReefTotal) > 0.55 &&
            muddyDeltaBiogenic < 0.001 * clearReefBiogenic && coldPolarBiogenic == 0.0 && deepAbyssBiogenic == 0.0 &&
            pelagicPlateauBiogenic > 0.0 && pelagicPlateauBiogenic < 0.10 * clearReefBiogenic &&
            bleachedBiogenic == 0.0 && dryLandBiogenic == 0.0,
        "Clear warm oxic reef thrives; muddy delta suppressed; cold/abyss/bleached/dry remain strictly 0");

    // 2. Zero controls: anoxic pre-GOE ocean (P_O2 = 0), dry Mars (water = 0), hot Venus (735 K), and !enableBiosphere.
    auto anoxicPlanet = columns;
    configureOxicCarbonateAtmosphere(anoxicPlanet, 400.0, 0.0, 78'000.0, 295.0);
    anoxicPlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms = depositMass;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(anoxicPlanet, depositMass, 0.0, 0.0);

    auto dryMarsPlanet = columns;
    std::fill(dryMarsPlanet.waterMassKilograms.begin(), dryMarsPlanet.waterMassKilograms.end(), 0.0);
    dryMarsPlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms = depositMass;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(dryMarsPlanet, depositMass, 0.0, 0.0);

    auto hotVenusPlanet = columns;
    std::fill(hotVenusPlanet.surfaceTemperatureKelvin.begin(), hotVenusPlanet.surfaceTemperatureKelvin.end(), 735.0);
    hotVenusPlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms = depositMass;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(hotVenusPlanet, depositMass, 0.0, 0.0);

    auto abioticDisabledPlanet = columns;
    abioticDisabledPlanet.parameters.enableBiosphere = false;
    abioticDisabledPlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms = depositMass;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(abioticDisabledPlanet, depositMass, 0.0, 0.0);

    auto anoxicAbioticReference = columns;
    anoxicAbioticReference.parameters.enableBiosphere = false;
    configureOxicCarbonateAtmosphere(anoxicAbioticReference, 400.0, 0.0, 100'000.0, 298.0);
    anoxicAbioticReference.atmosphere.crustCarbonateCarbonDioxideMassKilograms = depositMass;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(anoxicAbioticReference, depositMass, 0.0, 0.0);

    auto disabledAtmospherePlanet = columns;
    disabledAtmospherePlanet.parameters.enableAtmosphere = false;
    disabledAtmospherePlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms = depositMass;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(disabledAtmospherePlanet, depositMass, 0.0, 0.0);

    requireSimulationCondition(
        failures,
        rockCycle::sumVectorCompensated(anoxicPlanet.biogenicCarbonateCarbonDioxideMassKilograms) == 0.0 &&
            rockCycle::sumVectorCompensated(dryMarsPlanet.biogenicCarbonateCarbonDioxideMassKilograms) == 0.0 &&
            rockCycle::sumVectorCompensated(hotVenusPlanet.biogenicCarbonateCarbonDioxideMassKilograms) == 0.0 &&
            rockCycle::sumVectorCompensated(abioticDisabledPlanet.biogenicCarbonateCarbonDioxideMassKilograms) == 0.0 &&
            rockCycle::sumVectorCompensated(disabledAtmospherePlanet.biogenicCarbonateCarbonDioxideMassKilograms) ==
                0.0 &&
            rockCycle::bitwiseDoubleVectorsEqual(anoxicPlanet.crustCarbonateCarbonDioxideMassKilograms,
                                                 anoxicAbioticReference.crustCarbonateCarbonDioxideMassKilograms),
        "Anoxic pre-GOE, dry Mars, hot Venus, !enableBiosphere, and !enableAtmosphere produce strictly 0 biogenic "
        "carbonate with exact abiotic parity");
}

void checkFerrarioCoastalWaveAttenuationAndParity(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 298.0, true);
    requireSimulationCondition(failures, built.has_value(), "Ferrario coastal reef planet initializes");
    if (!built) {
        return;
    }
    auto baseColumns = std::move(*built);
    const auto& grid = *baseColumns.grid;
    const std::uint32_t cellCount = baseColumns.columnCount();
    baseColumns.parameters.enableBiosphere = true;
    configureOxicCarbonateAtmosphere(baseColumns, 400.0, 21'223.0, 78'000.0, 298.0);

    // Split sphere into western open ocean (d = 2,000 m offshore, d = 20 m coastal shallow shelf) and eastern rocky
    // highland (+1,800 m) with a steep meridional temperature gradient driving steady trade/westerly winds and swell.
    std::vector<std::uint32_t> shallowCoastalOceanCells{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const double surfaceTemperature = 275.0 + 30.0 * (1.0 - std::abs(direction.coordinateY));
        const bool isLand = direction.coordinateX > 0.15;
        if (isLand) {
            rockCycle::configureColumnCrustAndThermalState(baseColumns, cellIndex, 7'000.0, 28'000.0, 400.0,
                                                           surfaceTemperature);
            baseColumns.waterMassKilograms[cellIndex] = 0.0;
            baseColumns.brittleDamage[cellIndex] = 0.40;
        } else {
            bool touchesLand = false;
            const std::uint8_t degree = grid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < degree; ++slot) {
                const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
                if (neighborIndex < cellCount && grid.cellDirections[neighborIndex].coordinateX > 0.15) {
                    touchesLand = true;
                    break;
                }
            }
            const double depthMeters = touchesLand ? 20.0 : 2'200.0;
            rockCycle::configureColumnCrustAndThermalState(baseColumns, cellIndex, 7'000.0, touchesLand ? 6'000.0 : 0.0,
                                                           400.0, surfaceTemperature);
            baseColumns.waterMassKilograms[cellIndex] = depthMeters * area * waterDensity;
            if (touchesLand) {
                shallowCoastalOceanCells.push_back(cellIndex);
            }
        }
    }
    planetColumns::computeColumnIsostasy(baseColumns);

    const auto runCoastalAbrasion = [](planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
        const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(*columns.grid);
        const std::uint32_t count = columns.columnCount();
        const std::size_t edgeCount = columns.edgeCount();
        const std::size_t cellChunk = planetColumns::chooseDeterministicColumnChunkSize(count);
        const std::size_t edgeChunk = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
        columnErosion::ColumnErosionWorkspace workspace{};
        workspace.resize(count, edgeCount, planetColumns::computeDeterministicChunkCount(count, cellChunk),
                         planetColumns::computeDeterministicChunkCount(edgeCount, edgeChunk));
        return columnErosion::evaluateCoastalWaveAbrasion(columns, *compactGeometry, 0.0,
                                                          2.0e6 * chronology::secondsPerJulianYear, cellChunk,
                                                          edgeChunk, workspace, workQueue);
    };

    // 1. Bare basalt shelf vs mature 16 m shallow barrier reef shelf.
    auto bareShelfColumns = baseColumns;
    auto reefShelfColumns = baseColumns;
    double addedCarbonateTotal = 0.0;
    for (const std::uint32_t shelfCell : shallowCoastalOceanCells) {
        const double area = grid.cellAreasSquareMeters[shelfCell];
        const double reefCarbonDioxideMass = (16.0 * area * planetColumns::carbonateRockDensityKilogramsPerCubicMeter) /
                                             planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
        reefShelfColumns.crustCarbonateCarbonDioxideMassKilograms[shelfCell] = reefCarbonDioxideMass;
        reefShelfColumns.biogenicCarbonateCarbonDioxideMassKilograms[shelfCell] = reefCarbonDioxideMass;
        planetColumns::seedColumnStratigraphyFromBulkScalars(reefShelfColumns, shelfCell);
        addedCarbonateTotal += reefCarbonDioxideMass;
    }
    reefShelfColumns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = addedCarbonateTotal;

    auto reefShelfMultiThread = reefShelfColumns;
    auto abioticReefColumns = reefShelfColumns;
    abioticReefColumns.parameters.enableBiosphere = false;
    auto abioticBareColumns = baseColumns;
    abioticBareColumns.parameters.enableBiosphere = false;

    core::WorkQueue workQueue(4U);
    const auto bareResult = runCoastalAbrasion(bareShelfColumns, nullptr);
    const auto reefResult = runCoastalAbrasion(reefShelfColumns, nullptr);
    const auto reefMultiResult = runCoastalAbrasion(reefShelfMultiThread, &workQueue);
    const auto abioticReefResult = runCoastalAbrasion(abioticReefColumns, nullptr);
    const auto abioticBareResult = runCoastalAbrasion(abioticBareColumns, nullptr);

    const double transportRatio =
        bareResult.transportedCrustMassKilograms > 0.0
            ? (reefResult.transportedCrustMassKilograms / bareResult.transportedCrustMassKilograms)
            : 1.0;
    const double retreatRatio = bareResult.maximumCoastalRetreatMeters > 0.0
                                    ? (reefResult.maximumCoastalRetreatMeters / bareResult.maximumCoastalRetreatMeters)
                                    : 1.0;
    const double attenuationPercent = 100.0 * (1.0 - transportRatio);
    if (currentTest.verbose) {
        std::printf("  [Ferrario Wave Damping] bareMass=%.3e reefMass=%.3e attenuation=%.1f%% retreatRatio=%.3f "
                    "abioReef=%.3e abioBare=%.3e 1T==4T=%d\n",
                    bareResult.transportedCrustMassKilograms, reefResult.transportedCrustMassKilograms,
                    attenuationPercent, retreatRatio, abioticReefResult.transportedCrustMassKilograms,
                    abioticBareResult.transportedCrustMassKilograms,
                    rockCycle::bitwiseRockCycleArraysEqual(reefShelfColumns, reefShelfMultiThread) ? 1 : 0);
    }

    requireSimulationCondition(
        failures,
        bareResult.transportedCrustMassKilograms > 0.0 && transportRatio >= 0.18 && transportRatio <= 0.25 &&
            retreatRatio >= 0.18 && retreatRatio <= 0.25 &&
            reefResult.transportedCrustMassKilograms == reefMultiResult.transportedCrustMassKilograms &&
            rockCycle::bitwiseRockCycleArraysEqual(reefShelfColumns, reefShelfMultiThread) &&
            abioticReefResult.transportedCrustMassKilograms == abioticBareResult.transportedCrustMassKilograms &&
            abioticReefResult.maximumCoastalRetreatMeters == abioticBareResult.maximumCoastalRetreatMeters &&
            verifyBiogenicSubPartitionBounds(reefShelfColumns),
        "Ferrario shallow barrier reef attenuates coastal cliff abrasion by ~80% with 1T==4T and abiotic parity");
}

void checkUpliftedFossilPreservationAndCoupledConservation(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 296.0, true);
    requireSimulationCondition(failures, built.has_value(), "Biogenic reef integration planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    columns.parameters.enableBiosphere = true;
    columns.parameters.enableBolideBombardment = false;
    configureOxicCarbonateAtmosphere(columns, 500.0, 21'223.0, 78'000.0, 296.0);

    // Build half warm shallow reef ocean, half continent, then deposit initial biogenic reefs.
    std::uint32_t upliftedReefCell = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isLand = direction.coordinateX > 0.10;
        if (isLand) {
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 24'000.0, 380.0, 295.0);
            columns.waterMassKilograms[cellIndex] = 0.0;
        } else {
            const bool isShallowShelf = direction.coordinateX > -0.35;
            const double depthMeters = isShallowShelf ? 18.0 : 2'200.0;
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, isShallowShelf ? 8'000.0 : 0.0,
                                                           380.0, 299.0);
            columns.waterMassKilograms[cellIndex] = depthMeters * area * waterDensity;
            if (isShallowShelf) {
                upliftedReefCell = cellIndex;
            }
        }
    }
    constexpr double initialCarbonate = 6.0e19;
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = initialCarbonate;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(columns, initialCarbonate, 0.0, 0.0);
    planetColumns::computeColumnIsostasy(columns);

    const double initialBiogenicSum =
        rockCycle::sumVectorCompensated(columns.biogenicCarbonateCarbonDioxideMassKilograms);
    requireSimulationCondition(failures,
                               initialBiogenicSum > 0.30 * initialCarbonate &&
                                   columns.biogenicCarbonateCarbonDioxideMassKilograms[upliftedReefCell] > 0.0 &&
                                   verifyBiogenicSubPartitionBounds(columns),
                               "Oxic tropical reef shelf builds substantial biogenic carbonate sub-partition");

    // 1. Tectonic uplift above sea level (waterMass = 0, thickened felsic orogen): fossil reef stays preserved!
    auto upliftedPlanet = columns;
    const double reefBeforeUplift = upliftedPlanet.biogenicCarbonateCarbonDioxideMassKilograms[upliftedReefCell];
    const double area = grid.cellAreasSquareMeters[upliftedReefCell];
    upliftedPlanet.waterMassKilograms[upliftedReefCell] = 0.0;
    upliftedPlanet.felsicMassKilograms[upliftedReefCell] +=
        18'000.0 * area * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    planetColumns::seedColumnStratigraphyFromBulkScalars(upliftedPlanet, upliftedReefCell);
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(upliftedPlanet, upliftedReefCell);
    upliftedPlanet.crustInternalEnergyJoules[upliftedReefCell] =
        bulk.totalMassKilograms *
        planetColumns::crustSpecificEnthalpyJoulesPerKilogram(380.0, bulk.felsicMassFraction, bulk.ironMassFraction);
    planetColumns::computeColumnIsostasy(upliftedPlanet);

    // Advect plates gently and verify sub-partition invariant & preservation of uplifted fossil reef.
    std::vector<double> edgeNormalVelocities(grid.edges.size(), 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        edgeNormalVelocities[edgeIndex] = ((edgeIndex % 2U == 0U) ? 0.03 : -0.025) / chronology::secondsPerJulianYear;
    }
    columnTectonics::ColumnTectonicsStepSummary tectonicsSummary{};
    columnTectonics::advectAndDifferentiateCrustalColumns(
        upliftedPlanet, edgeNormalVelocities, 2.0e6 * chronology::secondsPerJulianYear, 4U, tectonicsSummary);
    const double fossilAfterAdvection = upliftedPlanet.biogenicCarbonateCarbonDioxideMassKilograms[upliftedReefCell];
    const double postAdvectionCarbonateSum =
        rockCycle::sumVectorCompensated(upliftedPlanet.crustCarbonateCarbonDioxideMassKilograms);
    const double advectionClosureDrift = std::abs(postAdvectionCarbonateSum - initialCarbonate) / initialCarbonate;
    requireSimulationCondition(
        failures,
        verifyBiogenicSubPartitionBounds(upliftedPlanet) && advectionClosureDrift < 1.0e-14 &&
            upliftedPlanet.waterMassKilograms[upliftedReefCell] == 0.0 && fossilAfterAdvection > 0.5 * reefBeforeUplift,
        "Uplifted subaerial fossil reef survives plate advection with < 1e-14 carbonate closure");

    // 2. Impact excavation proportionally scales biogenic carbonate on excavated cells while preserving closure.
    auto impactPlanet = upliftedPlanet;
    const double characteristicSpacing = std::sqrt(grid.cellAreasSquareMeters[upliftedReefCell]);
    const auto craterDimensions = crustalImpacts::computeVolumeConservingCraterDimensions(
        3.5 * characteristicSpacing, impactPlanet.parameters.surfaceGravityMetersPerSecondSquared);
    const auto& impactDirection = grid.cellDirections[upliftedReefCell];
    crustalImpacts::ImpactCraterRecord crater{
        .centerDirectionX = static_cast<float>(impactDirection.coordinateX),
        .centerDirectionY = static_cast<float>(impactDirection.coordinateY),
        .centerDirectionZ = static_cast<float>(impactDirection.coordinateZ),
        .rimRadiusMeters = static_cast<float>(craterDimensions.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(craterDimensions.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(craterDimensions.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(craterDimensions.centralUpliftHeightMeters),
        .hostCellIndex = upliftedReefCell,
    };
    crustalImpacts::BolideImpactSurfaceResponse impactResponse{};
    impactResponse.lithosphericPenetrationRatio = 0.7;
    columnImpacts::ProjectileMaterialComposition projectile{};
    projectile.silicateMassFraction = 1.0;
    columnImpacts::ColumnImpactApplicationWorkspace impactWorkspace{};
    columnImpacts::ColumnImpactStepSummary impactSummary{};
    double meltWeightSum = 0.0;
    double accretionWeightSum = 0.0;
    const double biogenicBeforeImpact = impactPlanet.biogenicCarbonateCarbonDioxideMassKilograms[upliftedReefCell];
    const bool excavated = columnImpacts::excavateResolvedColumnImpactBasin(
        impactPlanet, upliftedReefCell, crater, impactResponse, projectile, 1.0e15, 1.0e21,
        impactPlanet.parameters.surfaceGravityMetersPerSecondSquared, characteristicSpacing, impactWorkspace,
        impactSummary, meltWeightSum, accretionWeightSum);
    const double postImpactCarbonateSum =
        rockCycle::sumVectorCompensated(impactPlanet.crustCarbonateCarbonDioxideMassKilograms);
    const double impactCarbonateDrift = std::abs(postImpactCarbonateSum - initialCarbonate) / initialCarbonate;
    requireSimulationCondition(
        failures,
        excavated && verifyBiogenicSubPartitionBounds(impactPlanet) && impactCarbonateDrift < 1.0e-14 &&
            impactPlanet.biogenicCarbonateCarbonDioxideMassKilograms[upliftedReefCell] < biogenicBeforeImpact,
        "Impact excavation proportionally scales biogenic carbonate with exact < 1e-14 carbonate closure");

    // 3. Subduction & thermal decarbonation proportionally withdraw biogenic carbonate with < 1e-13 closure.
    auto decarbonationPlanet = upliftedPlanet;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        decarbonationPlanet.surfaceTemperatureKelvin[cellIndex] = 1'120.0;
    }
    columnAtmosphere::VolcanicAtmosphereForcing subductionForcing{};
    subductionForcing.subductedBasaltRecycledKilograms = 1.0e18;
    const time::PhysicalInterval decarbonationInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e5 * chronology::secondsPerJulianYear)},
    };
    const double biogenicBeforeDecarbonation =
        rockCycle::sumVectorCompensated(decarbonationPlanet.biogenicCarbonateCarbonDioxideMassKilograms);
    auto atmosphereResult = columnAtmosphere::evolveColumnAtmosphere(decarbonationPlanet, decarbonationInterval,
                                                                     subductionForcing, {}, nullptr, true);
    const double biogenicAfterDecarbonation =
        rockCycle::sumVectorCompensated(decarbonationPlanet.biogenicCarbonateCarbonDioxideMassKilograms);
    const double postDecarbonationSum =
        rockCycle::sumVectorCompensated(decarbonationPlanet.crustCarbonateCarbonDioxideMassKilograms);
    const double decarbonationTarget = decarbonationPlanet.atmosphere.crustCarbonateCarbonDioxideMassKilograms;
    const double decarbonationDrift =
        std::abs(postDecarbonationSum - decarbonationTarget) / std::max(decarbonationTarget, 1.0);
    requireSimulationCondition(
        failures,
        atmosphereResult.has_value() && verifyBiogenicSubPartitionBounds(decarbonationPlanet) &&
            decarbonationDrift < 1.0e-13 && biogenicAfterDecarbonation < biogenicBeforeDecarbonation,
        "Subduction and thermal decarbonation proportionally reduce biogenic carbonate with < 1e-13 closure");

    // 4. Full coupled post-GOE advancePlanetColumns step: < 1e-13 C/O2/mass/energy conservation, valid state, and
    //    exact 1T == 4T bitwise parity including biogenicCarbonateCarbonDioxideMassKilograms.
    const auto balanceBefore = planetColumns::validateAndComputePlanetColumnBalance(columns);
    requireSimulationCondition(failures, balanceBefore.has_value(), "Pre-step reef planet validates cleanly");
    if (!balanceBefore) {
        return;
    }
    const time::PhysicalInterval coupledInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4'000.0e6 * chronology::secondsPerJulianYear)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs singleInputs{.workQueue = nullptr, .enableSurfaceErosion = true};
    const planetEvolution::PlanetStepInputs multiInputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
    auto singleStep = planetEvolution::advancePlanetColumns(columns, coupledInterval, singleInputs);
    auto multiStep = planetEvolution::advancePlanetColumns(columns, coupledInterval, multiInputs);
    if (currentTest.verbose && (!singleStep || !multiStep)) {
        std::printf("  [BiogenicReef advancePlanetColumns error] single='%s' multi='%s'\n",
                    singleStep ? "ok" : singleStep.error().c_str(), multiStep ? "ok" : multiStep.error().c_str());
    }
    requireSimulationCondition(failures, singleStep.has_value() && multiStep.has_value(),
                               "Coupled biogenic-reef advancePlanetColumns succeeds on 1T and 4T");
    if (!singleStep || !multiStep) {
        return;
    }
    const auto balanceAfter = planetColumns::validateAndComputePlanetColumnBalance(singleStep->columns);
    requireSimulationCondition(failures, balanceAfter.has_value(), "Post-step reef planet validates cleanly");
    if (!balanceAfter) {
        return;
    }

    const double escapedWaterDelta =
        balanceAfter->cumulativeEscapedWaterMassKilograms - balanceBefore->cumulativeEscapedWaterMassKilograms;
    const double escapedCarbonDioxideDelta = balanceAfter->cumulativeEscapedCarbonDioxideMassKilograms -
                                             balanceBefore->cumulativeEscapedCarbonDioxideMassKilograms;
    const double escapedNitrogenDelta =
        balanceAfter->cumulativeEscapedNitrogenMassKilograms - balanceBefore->cumulativeEscapedNitrogenMassKilograms;
    const double escapedOxygenDelta =
        balanceAfter->cumulativeEscapedOxygenMassKilograms - balanceBefore->cumulativeEscapedOxygenMassKilograms;
    const double escapedSilicateDelta = balanceAfter->cumulativeEscapedSilicateVaporMassKilograms -
                                        balanceBefore->cumulativeEscapedSilicateVaporMassKilograms;
    const double totalEscapedMassDelta = escapedWaterDelta + escapedCarbonDioxideDelta + escapedNitrogenDelta +
                                         escapedOxygenDelta + escapedSilicateDelta;
    const double carbonDrift =
        std::abs((balanceAfter->totalConservedElementalCarbonMassKilograms -
                  balanceBefore->totalConservedElementalCarbonMassKilograms) +
                 atmosphereState::carbonMassFractionOfCarbonDioxide * escapedCarbonDioxideDelta) /
        std::max(balanceBefore->totalConservedElementalCarbonMassKilograms, 1.0);
    const double oxygenDrift =
        std::abs((balanceAfter->totalConservedRedoxOxygenMassKilograms -
                  balanceBefore->totalConservedRedoxOxygenMassKilograms) +
                 escapedOxygenDelta + atmosphereState::oxygenMassFractionOfCarbonDioxide * escapedCarbonDioxideDelta) /
        std::max(balanceBefore->totalConservedRedoxOxygenMassKilograms, 1.0);
    const double massDrift =
        std::abs((balanceAfter->totalMassKilograms - balanceBefore->totalMassKilograms) + totalEscapedMassDelta) /
        std::max(balanceBefore->totalMassKilograms, 1.0);
    const auto compensatedDelta = [](double afterValue, double afterCompensation, double beforeValue,
                                     double beforeCompensation) noexcept {
        return (afterValue - beforeValue) + (afterCompensation - beforeCompensation);
    };
    const double energyBudgetDelta = compensatedDelta(balanceAfter->cumulativeSolarInputEnergyJoules,
                                                      balanceAfter->cumulativeSolarInputEnergyCompensationJoules,
                                                      balanceBefore->cumulativeSolarInputEnergyJoules,
                                                      balanceBefore->cumulativeSolarInputEnergyCompensationJoules) +
                                     compensatedDelta(balanceAfter->cumulativeRadiogenicHeatJoules,
                                                      balanceAfter->cumulativeRadiogenicHeatCompensationJoules,
                                                      balanceBefore->cumulativeRadiogenicHeatJoules,
                                                      balanceBefore->cumulativeRadiogenicHeatCompensationJoules) -
                                     compensatedDelta(balanceAfter->cumulativeRadiatedEnergyJoules,
                                                      balanceAfter->cumulativeRadiatedEnergyCompensationJoules,
                                                      balanceBefore->cumulativeRadiatedEnergyJoules,
                                                      balanceBefore->cumulativeRadiatedEnergyCompensationJoules) -
                                     (balanceAfter->cumulativeEscapedAtmosphericEnergyJoules -
                                      balanceBefore->cumulativeEscapedAtmosphericEnergyJoules);
    const double energyDrift =
        std::abs((balanceAfter->totalInternalEnergyJoules - balanceBefore->totalInternalEnergyJoules) -
                 energyBudgetDelta) /
        std::max(balanceBefore->totalInternalEnergyJoules, 1.0);
    if (currentTest.verbose) {
        std::printf("  [Coupled Reef Conservation] carbonDrift=%.2e oxygenDrift=%.2e massDrift=%.2e energyDrift=%.2e "
                    "bioSum=%.3e\n",
                    carbonDrift, oxygenDrift, massDrift, energyDrift,
                    rockCycle::sumVectorCompensated(singleStep->columns.biogenicCarbonateCarbonDioxideMassKilograms));
    }
    requireSimulationCondition(
        failures,
        carbonDrift < 1.0e-13 && oxygenDrift < 1.0e-13 && massDrift < 1.0e-13 && energyDrift < 1.0e-13 &&
            verifyBiogenicSubPartitionBounds(singleStep->columns) &&
            rockCycle::bitwiseRockCycleArraysEqual(singleStep->columns, multiStep->columns),
        "Coupled biogenic-reef step preserves < 1e-13 elemental C/O2/mass/energy conservation and exact 1T==4T parity");
}

void checkMixedCarbonateAeolianDeflationPreservesBiogenicRatio(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(2U, 300.0, true);
    requireSimulationCondition(failures, built.has_value(), "Mixed-carbonate aeolian deflation planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const std::uint32_t cellCount = columns.columnCount();
    constexpr std::uint32_t highlandCell = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double felsicMeters = cellIndex == highlandCell ? 8'000.0 : 0.0;
        rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 1'000.0, felsicMeters, 340.0, 300.0);
        columns.waterMassKilograms[cellIndex] = 0.0;
        columns.brittleDamage[cellIndex] = 0.95;
    }
    constexpr double initialHighlandCarbonate = 1.0e15;
    constexpr double expectedBiogenicRatio = 0.40;
    columns.crustCarbonateCarbonDioxideMassKilograms[highlandCell] = initialHighlandCarbonate;
    columns.biogenicCarbonateCarbonDioxideMassKilograms[highlandCell] =
        expectedBiogenicRatio * initialHighlandCarbonate;
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = initialHighlandCarbonate;
    planetColumns::seedColumnStratigraphyFromBulkScalars(columns, highlandCell);
    planetColumns::computeColumnIsostasy(columns);

    const time::PhysicalInterval deflationInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(500.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto stepResult = columnAeolian::evolveColumnAeolian(columns, deflationInterval, std::stop_token{}, nullptr);
    const double finalHighlandCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[highlandCell];
    const double finalHighlandBiogenic = columns.biogenicCarbonateCarbonDioxideMassKilograms[highlandCell];
    const double deflatedFraction = (initialHighlandCarbonate - finalHighlandCarbonate) / initialHighlandCarbonate;
    const double finalBiogenicRatio =
        finalHighlandCarbonate > 0.0 ? (finalHighlandBiogenic / finalHighlandCarbonate) : 0.0;
    const double ratioDrift = std::abs(finalBiogenicRatio - expectedBiogenicRatio);
    const double totalCarbonateAfter =
        rockCycle::sumVectorCompensated(columns.crustCarbonateCarbonDioxideMassKilograms);
    const double closureError = std::abs(totalCarbonateAfter - initialHighlandCarbonate) / initialHighlandCarbonate;
    if (currentTest.verbose) {
        std::printf("  [Aeolian Mixed Carbonate] transported=%.3e kg deflatedFraction=%.3e ratio=%.12f drift=%.3e "
                    "closure=%.2e\n",
                    stepResult ? stepResult->transportedCrustMassKilograms : -1.0, deflatedFraction, finalBiogenicRatio,
                    ratioDrift, closureError);
    }
    requireSimulationCondition(
        failures,
        stepResult.has_value() && stepResult->transportedCrustMassKilograms > 0.0 && finalHighlandCarbonate > 0.0 &&
            deflatedFraction > 1.0e-8 && ratioDrift < 1.0e-6 * expectedBiogenicRatio * deflatedFraction &&
            ratioDrift < 1.0e-12 && closureError < 1.0e-14 && verifyBiogenicSubPartitionBounds(columns) &&
            planetColumns::validatePlanetColumnsState(columns).has_value(),
        "Mixed-carbonate aeolian deflation preserves exact biogenic carbonate fraction instead of concentrating it");
}

} // namespace

int runColumnBiogenicReefCoreTests() {
    int failures = 0;
    checkLocalBiogenicReefAndFerrarioLaws(failures);
    checkSpatialBiogenicCarbonateSelectivityAndZeroControls(failures);
    checkFerrarioCoastalWaveAttenuationAndParity(failures);
    checkMixedCarbonateAeolianDeflationPreservesBiogenicRatio(failures);
    return failures;
}

int runColumnBiogenicReefIntegrationTests() {
    int failures = 0;
    checkUpliftedFossilPreservationAndCoupledConservation(failures);
    return failures;
}

} // namespace derivean::simulation::test
