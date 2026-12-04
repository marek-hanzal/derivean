#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/constant/Mantle.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "tectonics/fn/BasinSubsidence.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/CrustWater.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numeric>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "BasinCompaction check failed: " << message << '\n';
    std::exit(1);
}

void checkAthyCompactionAndBackstripping() {
    // 1D Sclater & Christie (1980) backstripping & exact solid-grain conservation.
    const double testThicknesses[] = {1.0, 50.0, 500.0, 1000.0, 2500.0, 5000.0, 8000.0, 10000.0};
    for (int lith = 0; lith < 3; ++lith) {
        double prevH = 0.0, prevRho = 0.0;
        for (double hs : testThicknesses) {
            const double felM = lith == 0 ? hs : (lith == 1 ? 0.0 : 0.5 * hs);
            const double basM = lith == 0 ? 0.0 : (lith == 1 ? hs : 0.5 * hs);
            const auto params = petrology::sedimentCompactionParams(felM, basM);
            const auto c = petrology::compactSedimentColumn(felM, basM, physics::LiquidEquivalentDensity);
            const double residual = std::abs(
                c.compactedThicknessM + params.surfacePorosity * params.compactionScaleM
                    * core::exact::expm1(-c.compactedThicknessM / params.compactionScaleM) - hs);
            require(residual < 1.0e-13 * std::max(1.0, hs),
                    "Athy/Sclater-Christie Newton solve satisfies exact integral equation to < 1e-13");
            require(c.compactedThicknessM > prevH && c.bulkDensityKgM3 > prevRho,
                    "compacted thickness and bulk density increase strictly monotonically with burial");
            require(std::abs(c.poreHeightM - (c.compactedThicknessM - hs)) <= 1.0e-12 * std::max(1.0, c.compactedThicknessM),
                    "poreHeightM equals compactedThicknessM - solidThicknessM");
            const double expectedSolidMass = felM * petrology::FelsicDensity + basM * petrology::BasaltDensity;
            require(std::abs(c.solidMassKgM2 - expectedSolidMass) <= 1.0e-13 * expectedSolidMass,
                    "solidMassKgM2 conserves solid-grain mass to < 1e-13");
            const auto dryC = petrology::compactSedimentColumn(felM, basM, 0.0);
            require(dryC.compactedThicknessM == c.compactedThicknessM && dryC.bulkDensityKgM3 < c.bulkDensityKgM3,
                    "dry pores have lower bulk density than water-saturated pores at identical compaction");
            prevH = c.compactedThicknessM;
            prevRho = c.bulkDensityKgM3;
        }
    }

    const auto sandParams = petrology::sedimentCompactionParams(1.0, 0.0);
    const auto shaleParams = petrology::sedimentCompactionParams(0.0, 1.0);
    const double rhoSurfSand = petrology::sedimentLocalBulkDensityKgM3(0.0, sandParams);
    const double rho5kmSand = petrology::sedimentLocalBulkDensityKgM3(5000.0, sandParams);
    const double rho5kmShaleCol = petrology::compactSedimentColumn(0.0, 5000.0).bulkDensityKgM3;
    const double rho10kmSandCol = petrology::compactSedimentColumn(10000.0, 0.0).bulkDensityKgM3;
    require(rhoSurfSand > 1900.0 && rhoSurfSand < 2000.0, "surface saturated sandstone density ~1936 kg/m^3");
    require(rho5kmSand > 2550.0 && rho5kmShaleCol > 2550.0 && rho10kmSandCol > 2550.0,
            "buried sediment bulk density climbs past 2550 kg/m^3 at 5 km depth");

    // Smooth C1 diagenesis onset at SedimentDiagenesisDepthM = 4000 m.
    require(petrology::sedimentDiagenesisShare(4000.0, sandParams.compactionScaleM,
                                               mantle::SilicateThermalDiffusivity, 1.0e14) == 0.0,
            "no diagenetic lithification at or above 4000 m");
    const double diagJustBelow = petrology::sedimentDiagenesisShare(4010.0, sandParams.compactionScaleM,
                                                                    mantle::SilicateThermalDiffusivity, 1.0e14);
    const double diagDeep = petrology::sedimentDiagenesisShare(7000.0, sandParams.compactionScaleM,
                                                               mantle::SilicateThermalDiffusivity, 1.0e14);
    require(diagJustBelow > 0.0 && diagJustBelow < 1.0e-4 && diagDeep > 100.0 * diagJustBelow,
            "diagenesis turns on smoothly above 4000 m without a discontinuous cliff");

    // L5 column loading produces nonlinear compaction-enhanced subsidence with exact conservation.
    auto p = planet::evolvePlanet(42, 0.0, 5);
    const double area = p.grid->area[0];
    p.lid.solidLid.assign(std::size_t(p.grid->cells), 80'000.0f);
    p.crust.basalt[0] = 7'000.0 * area;
    p.ledger.interiorBasalt -= p.crust.basalt[0];
    p.ocean.surfaceWater = 5'000.0 * area;
    p.ocean.marineCellM3.assign(std::size_t(p.grid->cells), 0.0);
    p.ocean.marineCellM3[0] = p.ocean.surfaceWater;
    p.ledger.waterInventory = p.ocean.surfaceWater;
    p.ledger.dissolvedWater = 0.0;
    p.topography.elevation.assign(std::size_t(p.grid->cells), 0.0f);
    p.climate.surfaceKelvin = 290.0;
    p.state.surfaceThermalResponse = 0.0;

    const auto bareLoad = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0);
    double subPerCompacted[3]{};
    const double loadsM[3] = {1000.0, 3000.0, 6000.0};
    for (int k = 0; k < 3; ++k) {
        const double delta = loadsM[k] * area - p.crust.sediment[0];
        p.crust.sediment[0] += delta;
        p.ledger.initialFelsic += delta;
        const auto load = tectonics::columnLoadAt(planet::planetColumnLoadView(p), 0);
        const auto comp = petrology::compactSedimentColumn(loadsM[k], 0.0, physics::LiquidEquivalentDensity);
        const double basementSubM = bareLoad.airyM - (load.airyM - comp.compactedThicknessM);
        subPerCompacted[k] = basementSubM / comp.compactedThicknessM;
    }
    require(subPerCompacted[0] > 0.5 && subPerCompacted[1] > subPerCompacted[0] && subPerCompacted[2] > subPerCompacted[1],
            "L5 sediment loading produces nonlinear compaction-enhanced basement subsidence per m of fill");
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12 &&
            planet::waterBudgetError(p) < 1.0e-12,
            "L5 compaction column loading preserves rock and water budgets to < 1e-12");

    std::cout << "  Probe 1 (Athy/Sclater-Christie): rho_surf=" << rhoSurfSand
              << " kg/m3, rho_5km_local=" << rho5kmSand
              << " kg/m3, rho_5km_shale_col=" << rho5kmShaleCol
              << " kg/m3, sub/h_comp=[" << subPerCompacted[0] << ", " << subPerCompacted[1]
              << ", " << subPerCompacted[2] << "]\n";
}

void checkPoreWaterExpulsionConservation() {
    auto p = planet::evolvePlanet(42, 0.0, 1);
    const std::size_t n = std::size_t(p.grid->cells);
    const double area = p.grid->area[0];
    p.lid.solidLid.assign(n, 90'000.0f);
    p.climate.surfaceKelvin = 290.0;
    p.state.surfaceThermalResponse = 0.0;
    p.state.surfacePressurePa = 101325.0;
    p.state.boilingKelvin = 373.15;
    std::fill(p.topography.elevation.begin(), p.topography.elevation.end(), 500.0f);
    p.topography.elevation[0] = -4000.0f;

    // Place 6 km solid felsic sediment (compacted > 7.5 km, well past 4 km diagenesis onset).
    const double initSedM = 6000.0;
    p.crust.sediment[0] = initSedM * area;
    p.ledger.initialFelsic += p.crust.sediment[0];
    const double initOcean = 10'000.0 * area;
    p.ocean.surfaceWater = initOcean;
    p.ocean.marineCellM3.assign(n, 0.0);
    p.ocean.marineCellM3[0] = initOcean;
    p.ledger.waterInventory = initOcean;
    p.ledger.dissolvedWater = 0.0;
    ocean::solveSeaLevel({
        *p.grid, p.topography.elevation, p.ocean,
        {p.hydrology.freshwaterCellM3, p.hydrology.freshwaterLevel, p.hydrology.freshwaterVolume},
        0.0, p.ledger.waterInventory, {}});

    // Step 1: wet submarine sediment traps exact Athy pore water into alteredCrust.shallowWater.
    const auto compInit = petrology::compactSedimentColumn(initSedM, 0.0, physics::LiquidEquivalentDensity);
    const double expectedPoreVol = compInit.poreHeightM * area;
    tectonics::stepCrustWater(planet::planetCrustWaterContext(p), 1.0e5);
    require(!p.crust.alteredCrust.empty() &&
            std::abs(p.crust.alteredCrust[0].shallowWater - expectedPoreVol) <= 1.0e-9 * expectedPoreVol,
            "fresh submerged sediment traps pore water up to area * poreHeightM");
    require(planet::waterBudgetError(p) < 1.0e-12 &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12,
            "pore-water trapping conserves global water and rock budgets to < 1e-12");

    // Step 2: burial diagenesis (> 4 km) lithifies sediment and expels exact excess pore water.
    const double surfBeforeDiag = p.ocean.surfaceWater;
    const double boundBeforeDiag = p.ledger.boundWater;
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(p), 50.0e6);
    const double sedAfterM = p.crust.sediment[0] / area;
    const auto compAfter = petrology::compactSedimentColumn(sedAfterM, 0.0, physics::LiquidEquivalentDensity);
    require(p.crust.felsic[0] > 0.0 && sedAfterM < initSedM,
            "deeply buried sediment (> 4 km) lithifies smoothly into crystalline felsic rock");
    require(p.ocean.surfaceWater > surfBeforeDiag && p.ledger.boundWater < boundBeforeDiag,
            "diagenetic compaction expels excess pore water back to surface ocean");
    require(std::abs(p.crust.alteredCrust[0].shallowWater - compAfter.poreHeightM * area) <= 1.0e-9 * expectedPoreVol,
            "remaining pore water matches post-diagenesis compacted pore height");
    require(planet::waterBudgetError(p) < 1.0e-12 &&
            tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-12,
            "diagenetic pore-water expulsion preserves water and rock conservation to < 1e-12");

    // Step 3: direct compaction / sediment reduction triggers conservative expulsion in stepCrustWater.
    const double removedSed = 0.5 * p.crust.sediment[0];
    p.crust.sediment[0] -= removedSed;
    p.crust.felsic[0] += removedSed;
    const double surfBeforeStep2 = p.ocean.surfaceWater;
    tectonics::stepCrustWater(planet::planetCrustWaterContext(p), 1.0e5);
    const auto compFinal = petrology::compactSedimentColumn(p.crust.sediment[0] / area, 0.0, physics::LiquidEquivalentDensity);
    require(p.ocean.surfaceWater > surfBeforeStep2 &&
            std::abs(p.crust.alteredCrust[0].shallowWater - compFinal.poreHeightM * area) <= 1.0e-9 * expectedPoreVol &&
            planet::waterBudgetError(p) < 1.0e-12,
            "stepCrustWater expels excess pore water conservatively when pore volume shrinks");

    // Step 4 (P2 #4): subaerial pore-water expulsion on a dry continental cell routes into freshwater, not marineCellM3.
    const std::size_t dryCell = 1;
    p.topography.elevation[dryCell] = 500.0f;
    p.ocean.oceanWet[dryCell] = 0;
    p.ocean.marineCellM3[dryCell] = 0.0;
    const double dryExcess = 200.0 * p.grid->area[dryCell];
    p.crust.alteredCrust[dryCell].shallowWater = dryExcess;
    p.ledger.boundWater += dryExcess;
    p.ledger.waterInventory += dryExcess;
    const double freshBefore = p.hydrology.freshwaterVolume;
    tectonics::stepCrustWater(planet::planetCrustWaterContext(p), 1.0e5);
    require(p.ocean.marineCellM3[dryCell] == 0.0 && p.hydrology.freshwaterVolume > freshBefore
            && p.hydrology.freshwaterCellM3[dryCell] > 0.0 && planet::waterBudgetError(p) < 1.0e-12,
            "subaerial pore-water expulsion on dry land must route to freshwater rather than marineCellM3");

    std::cout << "  Probe 2 (Pore-water expulsion): trapped=" << (expectedPoreVol / area)
              << " m, expelled_diag=" << ((p.ocean.surfaceWater - surfBeforeDiag) / area)
              << " m, waterErr=" << planet::waterBudgetError(p)
              << ", rockErr=" << tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) << '\n';
}

void checkTranstensionalPullApartSubsidence() {
    // Pure helper contract checks for #43 structural tagging.
    const double sHigh = 1.5e-7;
    require(tectonics::transtensionIntensity(0.5 * tectonics::TranstensionShearThreshold, 1.0e-9) == 0.0,
            "sub-threshold shear has zero transtension intensity");
    require(tectonics::transtensionIntensity(sHigh, 0.0) == 0.0,
            "pure strike-slip (divergence == 0) has zero transtension intensity");
    require(tectonics::transtensionIntensity(sHigh, -5.0e-8) == 0.0,
            "transpression (divergence < 0) has zero transtension intensity");
    require(tectonics::transtensionIntensity(sHigh, sHigh) == 0.0,
            "pure rift (divergence >= shearRate) has zero transtension intensity");
    const double paInt = tectonics::transtensionIntensity(sHigh, 6.0e-8);
    require(paInt > 0.20 && paInt < 0.80,
            "active releasing-bend transtension returns bounded positive intensity in (0, 1)");

    const auto makeBeltPlanet = [](double shear, double div) {
        auto p = planet::evolvePlanet(42, 0.0, 2);
        const std::size_t n = std::size_t(p.grid->cells);
        p.lid.solidLid.assign(n, 100'000.0f);
        p.lid.shearRate.assign(n, 0.0f);
        p.lid.divergence.assign(n, 0.0f);
        p.crust.cratonKeel.assign(n, 0.0f);
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.mantlePotentialKelvin = 1480.0;
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);
        for (std::size_t i = 0; i < n; ++i) {
            const double a = p.grid->area[i];
            p.crust.felsic[i] = 35'000.0 * a;
            p.crust.basalt[i] = 5'000.0 * a;
            p.ledger.initialFelsic += p.crust.felsic[i];
            p.ledger.interiorBasalt -= p.crust.basalt[i];
        }
        p.lid.shearRate[0] = float(shear);
        p.lid.divergence[0] = float(div);
        return p;
    };

    auto pullApart = makeBeltPlanet(sHigh, 6.0e-8);
    auto pureStrikeSlip = makeBeltPlanet(sHigh, 0.0);
    auto transpression = makeBeltPlanet(sHigh, -6.0e-8);

    const double airyBefore = tectonics::columnLoadAt(planet::planetColumnLoadView(pullApart), 0).airyM;
    const double lidBefore = pullApart.lid.solidLid[0];

    tectonics::exchangeCrust(planet::planetCrustExchangeInput(pullApart), 5.0e6);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(pureStrikeSlip), 5.0e6);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(transpression), 5.0e6);

    const double airyPA = tectonics::columnLoadAt(planet::planetColumnLoadView(pullApart), 0).airyM;
    const double airySS = tectonics::columnLoadAt(planet::planetColumnLoadView(pureStrikeSlip), 0).airyM;
    const double airyTP = tectonics::columnLoadAt(planet::planetColumnLoadView(transpression), 0).airyM;

    require(pullApart.lid.solidLid[0] < pureStrikeSlip.lid.solidLid[0] - 5'000.0 &&
            pullApart.lid.solidLid[0] < transpression.lid.solidLid[0] - 5'000.0,
            "releasing-bend pull-apart thins the lithosphere locally relative to strike-slip and transpression");
    require(airyPA < airyBefore - 300.0 && airyPA < airySS - 300.0 && airyPA < airyTP - 300.0,
            "pull-apart cell subsides locally relative to pure strike-slip and transpression");
    require(pureStrikeSlip.lid.solidLid[0] == transpression.lid.solidLid[0] &&
            std::abs(airySS - airyTP) < 1.0e-9,
            "pure strike-slip and transpression do not undergo pull-apart thinning");
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(pullApart)) < 1.0e-12 &&
            planet::waterBudgetError(pullApart) < 1.0e-12,
            "pull-apart stretching conserves rock and water budgets to < 1e-12");

    std::cout << "  Probe 3 (Pull-apart subsidence): intensity=" << paInt
              << ", dLid=" << (pullApart.lid.solidLid[0] - lidBefore)
              << " m, dAiry=" << (airyPA - airyBefore)
              << " m (vs strike-slip=" << (airySS - airyBefore)
              << " m), rockErr=" << tectonics::rockBudgetError(planet::planetRockBudgetInput(pullApart)) << '\n';
}

void checkIntracratonicSagBasin() {
    const auto makeCratonPlanet = [](double underplateBasaltM, int level = 2) {
        auto p = planet::evolvePlanet(42, 0.0, level);
        const std::size_t n = std::size_t(p.grid->cells);
        p.time = 2.0e9;
        p.lid.solidLid.assign(n, 160'000.0f);
        p.crust.cratonKeel.assign(n, 0.8f);
        p.crust.meltTime.assign(n, 0.0f);
        p.climate.surfaceKelvin = 288.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.mantlePotentialKelvin = 1480.0;
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);
        p.crust.alteredCrust.assign(n, {});
        for (std::size_t i = 0; i < n; ++i) {
            const double a = p.grid->area[i];
            p.crust.felsic[i] = 35'000.0 * a;
            p.ledger.initialFelsic += p.crust.felsic[i];
        }
        const double a0 = p.grid->area[0];
        if (underplateBasaltM > 0.0) {
            p.crust.basalt[0] = underplateBasaltM * a0;
            p.ledger.interiorBasalt -= p.crust.basalt[0];
            // Emplaced mafic sill underplate at t = 2.0 Gyr with trace catalytic water (~0.2 wt%).
            p.crust.meltTime[0] = float(p.time);
            const double w = p.crust.basalt[0] * (petrology::BasaltDensity / physics::LiquidEquivalentDensity) * 0.002;
            p.crust.alteredCrust[0].buriedWater = w;
            p.ledger.boundWater += w;
            p.ledger.waterInventory += w;
        }
        return p;
    };

    auto sag = makeCratonPlanet(10'000.0);
    auto ref = makeCratonPlanet(0.0);
    const double area0 = sag.grid->area[0];
    const double airyInitial = tectonics::columnLoadAt(planet::planetColumnLoadView(sag), 0).airyM;

    for (int step = 0; step < 10; ++step) {
        sag.time += 10.0e6;
        ref.time += 10.0e6;
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(sag), 10.0e6);
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(ref), 10.0e6);
    }

    const double airyAfter = tectonics::columnLoadAt(planet::planetColumnLoadView(sag), 0).airyM;
    const double unloadedSagM = airyInitial - airyAfter;
    const double residueM = sag.crust.alteredCrust[0].residue / area0;
    // Sediment-filled amplification factor for ~2450 kg/m^3 compacted clastics over 3200 kg/m^3 asthenosphere.
    const double estSedimentFilledBasinM = unloadedSagM * (petrology::AsthenosphereDensity / (petrology::AsthenosphereDensity - 2450.0));

    require(residueM > 2'000.0 && sag.crust.basalt[0] < 10'000.0 * area0,
            "cratonic mafic underplate progressively densifies into garnet-granulite/eclogite residue");
    require(unloadedSagM > 250.0 && estSedimentFilledBasinM > 1'000.0,
            "intracratonic mafic-underplate densification produces broad sag subsidence (~1-4 km sediment-filled)");
    require(sag.crust.cratonKeel[0] >= 0.79f && sag.lid.solidLid[0] >= 150'000.0f,
            "buoyant harzburgitic cratonKeel remains intact and stable during intracratonic sag");
    require(tectonics::rockBudgetError(planet::planetRockBudgetInput(sag)) < 1.0e-12 &&
            planet::waterBudgetError(sag) < 1.0e-12,
            "intracratonic sag densification conserves rock and water budgets to < 1e-12");

    // Verify multithreaded parallelFor execution (n = 2562 >= 1024) across all worker blocks is crash-free and bit-exact vs serial.
    auto parSerial = makeCratonPlanet(10'000.0, 4);
    for (std::size_t i = 256; i < std::size_t(parSerial.grid->cells); i += 256) {
        const double bVol = 10'000.0 * parSerial.grid->area[i];
        parSerial.crust.basalt[i] = bVol;
        parSerial.ledger.interiorBasalt -= bVol;
        parSerial.crust.meltTime[i] = float(parSerial.time);
        const double w = bVol * (petrology::BasaltDensity / physics::LiquidEquivalentDensity) * 0.002;
        parSerial.crust.alteredCrust[i].buriedWater = w;
        parSerial.ledger.boundWater += w;
        parSerial.ledger.waterInventory += w;
    }
    parSerial.time += 10.0e6;
    auto parMulti = parSerial;
    core::Workers workers(4);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(parSerial), 10.0e6, nullptr);
    tectonics::exchangeCrust(planet::planetCrustExchangeInput(parMulti), 10.0e6, &workers);
    for (std::size_t i = 0; i < std::size_t(parSerial.grid->cells); i += 256) {
        require(parSerial.crust.alteredCrust[i].residue > 0.0
                && parSerial.crust.alteredCrust[i].residue == parMulti.crust.alteredCrust[i].residue
                && parSerial.crust.basalt[i] == parMulti.crust.basalt[i],
                "multithreaded intracratonic sag must match serial execution bit-for-bit across all worker blocks");
    }

    std::cout << "  Probe 4 (Intracratonic sag): residue=" << residueM
              << " m, unloaded_sag=" << unloadedSagM
              << " m (sed-filled ~" << estSedimentFilledBasinM
              << " m), cratonKeel=" << sag.crust.cratonKeel[0]
              << ", lid=" << sag.lid.solidLid[0] << " m\n";
}

} // namespace

void testBasinCompaction() {
    checkAthyCompactionAndBackstripping();
    checkPoreWaterExpulsionConservation();
    checkTranstensionalPullApartSubsidence();
    checkIntracratonicSagBasin();
}
