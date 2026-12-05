#include "carbon/fn/Carbon.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "isostasy/fn/SurfaceElevation.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/GeologyPipeline.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "tectonics/fn/Crust.hpp"
#include "terrain/fn/Terrain.hpp"
#include "../tool/Arguments.hpp"
#include "../tool/ForensicCheckpoint.hpp"
#include "../tool/ForensicSample.hpp"
#include "../tool/TraceObserver.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <set>
#include <string>
#include <vector>

using namespace derivean;

namespace {

void require(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "FAIL [GeologyPipelineContracts]: " << msg << "\n";
        std::exit(1);
    }
}

struct RecordingObserver final : planet::GeologyObserver {
    std::vector<std::string> executedIds;
    std::set<std::string> subStages;
    int topLevelCount{0};
    double maxLandformSubstageAbsDeltaM{0.0};
    std::vector<double> lfBeforeRelief;

    void beforeNode(const planet::Planet& p, const planet::GeologyNodeEvent& ev) noexcept override {
        if (!ev.executed || !ev.isSubStage || ev.parentId != "landform.advance") return;
        const landform::Landform* lf = ev.stagedLandform ? ev.stagedLandform : p.landform.get();
        if (!lf) return;
        lfBeforeRelief.resize(lf->relief.size());
        for (size_t i = 0; i < lf->relief.size(); ++i)
            lfBeforeRelief[i] = double(lf->relief[i][0]) + double(lf->relief[i][1]) + double(lf->relief[i][2]) + double(lf->relief[i][3]);
    }
    void afterNode(const planet::Planet& p, const planet::GeologyNodeEvent& ev) noexcept override {
        if (!ev.executed) return;
        executedIds.emplace_back(ev.nodeId);
        if (ev.isSubStage) {
            subStages.emplace(ev.nodeId);
            if (ev.parentId == "landform.advance") {
                const landform::Landform* lf = ev.stagedLandform ? ev.stagedLandform : p.landform.get();
                if (lf && lf->relief.size() == lfBeforeRelief.size()) {
                    for (size_t i = 0; i < lf->relief.size(); ++i) {
                        const double after = double(lf->relief[i][0]) + double(lf->relief[i][1]) + double(lf->relief[i][2]) + double(lf->relief[i][3]);
                        maxLandformSubstageAbsDeltaM = std::max(maxLandformSubstageAbsDeltaM, std::abs(after - lfBeforeRelief[i]));
                    }
                }
            }
        } else {
            ++topLevelCount;
        }
    }
};

void checkConservation(const planet::Planet& p, const char* tag) {
    const double rErr = tectonics::rockBudgetError(planet::planetRockBudgetInput(p));
    const double wErr = planet::waterBudgetError(p);
    const auto cv = planet::planetCarbonView(p);
    const double cErr = carbon::carbonBudgetError(cv);
    const double caErr = carbon::calciumBudgetError(cv);
    if (!(rErr <= 1e-12 && wErr <= 1e-12 && cErr <= 1e-12 && caErr <= 1e-12)) {
        std::cerr << "FAIL conservation [" << tag << "]: rock=" << rErr
                  << " water=" << wErr << " carbon=" << cErr << " calcium=" << caErr << "\n";
        std::exit(1);
    }
}

void testContractVerifier() {
    using F = planet::GeologyField;
    using K = planet::GeologyNodeKind;
    using B = planet::GeologyBranch;

    const auto& def = planet::defaultGeologyPipeline();
    require(def.valid, "default canonical pipeline must validate");
    require(def.nodes.size() == 34, "canonical pipeline must have 34 nodes");
    require(!planet::formatGeologyPipeline(def, false).empty(), "text dump must be non-empty");
    require(planet::formatGeologyPipeline(def, true).find("flowchart TD") == 0, "mermaid dump must start with flowchart TD");

    // 1. Cycle rejection (A -> B -> A)
    const std::vector<planet::GeologyNodeSpec> cyclic{
        {"a", "g", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {"b"}, false, false},
        {"b", "g", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {"a"}, false, false},
    };
    require(!planet::validateGeologyPipeline(cyclic).valid, "cyclic graph must be rejected");

    // 2. Order violation (child listed before dependency)
    const std::vector<planet::GeologyNodeSpec> badOrder{
        {"child", "g", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {"parent"}, false, false},
        {"parent", "g", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {}, false, false},
    };
    require(!planet::validateGeologyPipeline(badOrder).valid, "out-of-order dependency must be rejected");

    // 3. Equilibration invariant violation derived purely from reads/writes (CrustLoad -> Elevation/Ocean without Equilibration)
    const std::vector<planet::GeologyNodeSpec> unequilibrated{
        {"writer", "g", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {}, false, false},
        {"reader", "g", K::Boundary, B::Always, F::Elevation, F::Climate, {"writer"}, false, false},
    };
    require(!planet::validateGeologyPipeline(unequilibrated).valid, "missing equilibration barrier before Elevation read must be rejected");

    const std::vector<planet::GeologyNodeSpec> unequilibratedOcean{
        {"writer", "g", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {}, false, false},
        {"reader", "g", K::Boundary, B::Always, F::Ocean, F::Climate, {"writer"}, false, false},
    };
    require(!planet::validateGeologyPipeline(unequilibratedOcean).valid, "missing equilibration barrier before Ocean read must be rejected");

    // 4. Boundary/Process node must NOT be allowed to claim clearsEquilibrationDirty=true
    const std::vector<planet::GeologyNodeSpec> fakeBarrier{
        {"writer", "g", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {}, false, false},
        {"fake", "g", K::Boundary, B::Always, F::CrustLoad, F::Elevation, {"writer"}, true, false},
        {"reader", "g", K::Boundary, B::Always, F::Elevation, F::Climate, {"fake"}, false, false},
    };
    require(!planet::validateGeologyPipeline(fakeBarrier).valid, "non-Equilibration node claiming clearsEquilibrationDirty must be rejected");

    // 5. Branch reachability: CrustLoad in Always cleared ONLY in PostImpact must fail on NoImpact path!
    const std::vector<planet::GeologyNodeSpec> impactOnlyClear{
        {"writer", "g", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {}, false, false},
        {"eq", "g", K::Equilibration, B::PostImpact, F::CrustLoad, F::Elevation | F::Ocean, {"writer"}, true, false},
        {"reader", "g", K::Boundary, B::Always, F::Elevation, F::Climate, {}, false, false},
    };
    require(!planet::validateGeologyPipeline(impactOnlyClear).valid, "PostImpact-only equilibration must be rejected on NoImpact paths");

    // 5b. Cross-phase dirtyParent isolation: CrustLoad in phaseA + CrustHydration in phaseB must NOT allow phaseB intraPhaseStaleOk to read stale Elevation!
    const std::vector<planet::GeologyNodeSpec> crossPhaseLeak{
        {"writerA", "phaseA", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {}, false, false},
        {"writerB", "phaseB", K::Process, B::Always, F::CrustLoad, F::CrustHydration, {"writerA"}, false, false},
        {"readerB", "phaseB", K::Process, B::Always, F::Elevation, F::Climate, {"writerB"}, false, true},
    };
    require(!planet::validateGeologyPipeline(crossPhaseLeak).valid,
            "CrustHydration in phaseB must not mask stale Elevation from phaseA");

    // 6. Equilibration barrier on Always satisfies invariant across all 6 execution paths
    const std::vector<planet::GeologyNodeSpec> equilibrated{
        {"writer", "g", K::Process, B::Always, F::CrustLoad, F::CrustLoad, {}, false, false},
        {"eq", "g", K::Equilibration, B::Always, F::CrustLoad, F::Elevation | F::Ocean, {"writer"}, true, false},
        {"reader", "g", K::Boundary, B::Always, F::Elevation | F::Ocean, F::Climate, {"eq"}, false, false},
    };
    require(planet::validateGeologyPipeline(equilibrated).valid, "equilibrated pipeline must validate");

    // 7. Reject disabling Equilibration or Boundary nodes or unknown names
    require(!planet::compileGeologyPipeline({{"equilibrate.postTectonics"}}).valid, "disabling Equilibration must fail");
    require(!planet::compileGeologyPipeline({{"carbon.step"}}).valid, "disabling Boundary must fail");
    require(!planet::compileGeologyPipeline({{"nonexistent.node"}}).valid, "disabling unknown node must fail");

    // 8. Accept valid Process disables & aliases
    const auto dis = planet::compileGeologyPipeline({{"aeolian", "coast", "impacts"}});
    require(dis.valid && dis.canonical, "valid Process disable aliases must compile and be canonical");
    require(!dis.isEnabled("aeolian.transportWet") && !dis.isEnabled("aeolian.transportDry"), "aeolian alias disables both");
    require(!dis.isEnabled("coast.erodeCoasts") && !dis.isEnabled("impacts.step"), "coast & impacts disabled");
    require(dis.disabledNodeIds().size() == 4, "disabledNodeIds lists all 4 disabled process nodes");
    require(dis.isEnabled("equilibrate.postTectonics"), "equilibration remains enabled");
    const auto eqPlan = planet::validateGeologyPipeline(equilibrated);
    require(eqPlan.valid && !eqPlan.canonical, "custom non-canonical spec must validate but not be marked canonical");
}

struct RetryAuditObserver final : planet::GeologyObserver {
    int attemptsStarted{0};
    int attemptsRolledBack{0};
    int attemptsCommitted{0};
    int activeAttemptNodes{0};
    int committedNodes{0};

    void onAttemptBegin(const planet::Planet&, double, int) noexcept override {
        ++attemptsStarted;
        activeAttemptNodes = 0;
    }
    void beforeNode(const planet::Planet&, const planet::GeologyNodeEvent&) noexcept override {}
    void afterNode(const planet::Planet&, const planet::GeologyNodeEvent& ev) noexcept override {
        if (ev.executed && !ev.isSubStage) ++activeAttemptNodes;
    }
    void onAttemptEnd(const planet::Planet&, bool committed) noexcept override {
        if (committed) { ++attemptsCommitted; committedNodes += activeAttemptNodes; }
        else { ++attemptsRolledBack; }
        activeAttemptNodes = 0;
    }
};

void testBitExactAndSubStagesAndAblation() {
    core::Workers w1(1);
    core::Workers w4(4);
    const grid::PlanetaryGridSpec fastSpec{2, 2, 4}; // compact L2/L4 mesh for fast <2 s deterministic contract checks

    // Evolve a base planet to 350 Myr (past magma-ocean closure into active wet plate tectonics).
    planet::Planet base = planet::evolvePlanet(42, 3.5e8, fastSpec, &w4);
    checkConservation(base, "base-350Myr");

    // 1. Default advanceGeology vs compiled pipeline (no observer) vs compiled pipeline (with observer) — bit-exact!
    const double targetAge = base.time + 2.0e7;
    planet::Planet refPlanet = base;
    planet::advanceGeology(refPlanet, targetAge, &w4);

    const auto refWire = planet::serializePlanet(refPlanet);
    planet::Planet pipeNoObs = base;
    planet::advanceGeologyWithPipeline(pipeNoObs, targetAge, planet::defaultGeologyPipeline(), nullptr, &w4);
    require(planet::serializePlanet(pipeNoObs) == refWire, "default pipeline must be bit-identical to advanceGeology");

    planet::Planet pipeObs4 = base;
    RecordingObserver obs4;
    planet::advanceGeologyWithPipeline(pipeObs4, targetAge, planet::defaultGeologyPipeline(), &obs4, &w4);
    require(planet::serializePlanet(pipeObs4) == refWire, "attaching GeologyObserver must not alter Planet state");
    require(obs4.topLevelCount > 0, "observer must receive top-level node events");
    require(obs4.subStages.contains("tectonics.rheology"), "sub-stage tectonics.rheology must fire");
    require(obs4.subStages.contains("tectonics.subduction"), "sub-stage tectonics.subduction must fire");
    require(obs4.subStages.contains("tectonics.moveCrust"), "sub-stage tectonics.moveCrust must fire");
    require(obs4.subStages.contains("tectonics.exchangeCrust"), "sub-stage tectonics.exchangeCrust must fire");
    require(obs4.subStages.contains("tectonics.structuralFabric"), "sub-stage tectonics.structuralFabric must fire");
    require(obs4.subStages.contains("landform.advect")
            && obs4.subStages.contains("landform.routeRunoff")
            && obs4.subStages.contains("landform.evolveChannels")
            && obs4.subStages.contains("landform.placeExchange"),
            "landform substages must fire on active wet planet");
    require(obs4.maxLandformSubstageAbsDeltaM > 1e-6,
            "landform substages must observe non-zero stagedLandform relief deltas before atomic commit");

    // 2. 1-vs-4 worker bit-exact determinism with active pipeline & observer.
    planet::Planet pipeObs1 = base;
    RecordingObserver obs1;
    planet::advanceGeologyWithPipeline(pipeObs1, targetAge, planet::defaultGeologyPipeline(), &obs1, &w1);
    require(planet::serializePlanet(pipeObs1) == refWire, "1-vs-4 worker pipeline run must be bit-identical");
    require(obs1.executedIds == obs4.executedIds, "1-vs-4 worker observer event sequence must be identical");

    // 3. Fail-closed contract on invalid or non-canonical pipelines (zero Planet mutation).
    {
        const auto badPlan = planet::compileGeologyPipeline({{"equilibrate.postTectonics"}});
        require(!badPlan.valid, "invalid plan must not validate");
        planet::Planet untouched = base;
        const auto wireBefore = planet::serializePlanet(untouched);
        const auto st = planet::stepSingleGeologyWithPipeline(untouched, 3.5e6, badPlan, nullptr, &w4);
        require(!st.committed, "invalid pipeline must fail closed");
        require(!planet::advanceGeologyWithPipeline(untouched, base.time + 1.0e7, badPlan, nullptr, &w4), "advance must fail closed");
        require(planet::serializePlanet(untouched) == wireBefore, "failed-closed pipeline must not mutate Planet");
    }

    // 4. Transactional retry lifecycle hooks: failed trial triggers onAttemptEnd(false) and is discarded cleanly.
    {
        planet::Planet pRetry = base;
        pRetry.faultInjection = std::make_shared<planet::GeologyFaultInjection>();
        pRetry.faultInjection->kind = planet::GeologyFaultKind::FlexureNonConvergent;
        pRetry.faultInjection->remainingFailures = 1;
        RetryAuditObserver robs;
        const auto st = planet::stepSingleGeologyWithPipeline(pRetry, 3.5e6, planet::defaultGeologyPipeline(), &robs, &w4);
        require(st.committed && st.retriesUsed == 1, "fault-injected step must succeed on dt/2 retry");
        require(robs.attemptsStarted == 2 && robs.attemptsRolledBack == 1 && robs.attemptsCommitted == 1,
                "observer must receive 1 rolled-back attempt and 1 committed attempt");
        require(robs.committedNodes > 0 && robs.committedNodes <= 34, "committed attempt records single-step nodes only");
        checkConservation(pRetry, "retry-committed");
    }

    // 4b. Snowball deglaciation without impact through commit: shelf sediment transfer MUST trigger
    // equilibrate.postSnowballCap so committed topography/water match the new crustal load.
    {
        planet::Planet pSnow = base;
        pSnow.state.snowballActive = true;
        const size_t nCells = size_t(pSnow.grid->cells);
        for (size_t i = 0; i < nCells; ++i) {
            const double depth = pSnow.ocean.seaLevel - double(pSnow.topography.elevation[i]);
            if (depth <= 0.0) {
                pSnow.ice.occupancyYears[i] = std::max(pSnow.ice.occupancyYears[i], 2.0e5f);
                const double addF = std::min(pSnow.ledger.interiorFelsic * 0.01, 200.0 * pSnow.grid->area[i]);
                if (addF > 0.0) { pSnow.crust.sediment[i] += addF; pSnow.ledger.interiorFelsic -= addF; }
                const double addB = std::min(pSnow.ledger.interiorBasalt * 1e-4, 200.0 * pSnow.grid->area[i]);
                if (addB > 0.0) { pSnow.crust.basaltSediment[i] += addB; pSnow.ledger.interiorBasalt -= addB; }
            }
        }
        const auto noImpPlan = planet::compileGeologyPipeline({{"impacts"}});
        require(noImpPlan.valid, "no-impacts plan must compile");
        RecordingObserver snowObs;
        const auto st = planet::stepSingleGeologyWithPipeline(pSnow, 3.5e6, noImpPlan, &snowObs, &w4);
        require(st.committed, "no-impact snowball deglaciation step must commit");
        const bool ranCap = std::find(snowObs.executedIds.begin(), snowObs.executedIds.end(), "carbon.snowballCap") != snowObs.executedIds.end();
        const bool ranEq = std::find(snowObs.executedIds.begin(), snowObs.executedIds.end(), "equilibrate.postSnowballCap") != snowObs.executedIds.end();
        const bool ranImpEq = std::find(snowObs.executedIds.begin(), snowObs.executedIds.end(), "equilibrate.postImpact") != snowObs.executedIds.end();
        require(ranCap && ranEq && !ranImpEq, "no-impact snowball deglaciation must execute carbon.snowballCap + equilibrate.postSnowballCap");
        checkConservation(pSnow, "snowball-deglaciation-no-impact");
        // Verify committed elevation already reflects the post-transfer load (re-solving flexure changes elevation <= 1 m).
        const auto elevBefore = pSnow.topography.elevation;
        planet::Planet pCheck = pSnow;
        const auto fl = isostasy::updateElevation(planet::planetElevationContext(pCheck), &w4);
        double maxElevDrift = 0.0;
        for (size_t i = 0; i < elevBefore.size(); ++i)
            maxElevDrift = std::max(maxElevDrift, std::abs(double(pCheck.topography.elevation[i]) - double(elevBefore[i])));
        require(fl.converged && maxElevDrift <= 1.0, "post-snowball-cap elevation must already be equilibrated with transferred shelf sediment");

        // Verify detached-basin water-load closure AND budget-exhaustion reporting:
        // Two dry/land cells forming a closed freshwater basin with zero change to main ocean seaLevel/oceanWet.
        planet::Planet pBasin = pSnow;
        int cellA = -1, cellB = -1;
        for (int i = 0; i < pBasin.grid->cells && cellA < 0; ++i) {
            if (pBasin.ocean.oceanWet[size_t(i)] != 0) continue;
            for (uint8_t k = 0; k < pBasin.grid->degree[size_t(i)]; ++k) {
                const int nb = pBasin.grid->neighbors[size_t(i)][k];
                if (nb >= 0 && pBasin.ocean.oceanWet[size_t(nb)] == 0) { cellA = i; cellB = nb; break; }
            }
        }
        require(cellA >= 0 && cellB >= 0, "wet planet must have two adjacent non-ocean cells for detached basin test");
        pBasin.hydrology.freshwaterCellM3.assign(size_t(pBasin.grid->cells), 0.0);
        pBasin.hydrology.freshwaterLevel.assign(size_t(pBasin.grid->cells), ocean::DryWaterLevel);
        const double aA = pBasin.grid->area[size_t(cellA)], aB = pBasin.grid->area[size_t(cellB)];
        const double basinVol = 40.0 * (aA + aB); // 40 m initial depth in both detached basin cells
        pBasin.hydrology.freshwaterCellM3[size_t(cellA)] = 40.0 * aA;
        pBasin.hydrology.freshwaterCellM3[size_t(cellB)] = 40.0 * aB;
        pBasin.hydrology.freshwaterLevel[size_t(cellA)] = double(pBasin.topography.elevation[size_t(cellA)]) + 40.0;
        pBasin.hydrology.freshwaterLevel[size_t(cellB)] = double(pBasin.topography.elevation[size_t(cellB)]) + 40.0;
        int settleCalls = 0;
        const auto settleDetachedBasin = [&](planet::Planet& target) {
            return [&](bool) {
                ++settleCalls;
                const double zA = double(target.topography.elevation[size_t(cellA)]);
                const double zB = double(target.topography.elevation[size_t(cellB)]);
                // Equal-head redistribution across the two closed-basin cells (main ocean untouched!).
                const double head = (basinVol + zA * aA + zB * aB) / (aA + aB);
                const double dA = std::max(0.0, head - zA), dB = std::max(0.0, head - zB);
                target.hydrology.freshwaterCellM3[size_t(cellA)] = dA * aA;
                target.hydrology.freshwaterCellM3[size_t(cellB)] = dB * aB;
                target.hydrology.freshwaterLevel[size_t(cellA)] = dA > 0.0 ? head : ocean::DryWaterLevel;
                target.hydrology.freshwaterLevel[size_t(cellB)] = dB > 0.0 ? head : ocean::DryWaterLevel;
            };
        };
        // Perturb cellA crust load so flexure lifts cellA relative to cellB -> detached basin shifts water load >= 10 m.
        pBasin.crust.felsic[size_t(cellA)] += 5000.0 * aA;
        // (a) Exhausted budget (maxHydroIters = 1): inner solve converges, coupledConverged MUST be false!
        planet::Planet pExhaust = pBasin;
        settleCalls = 0;
        const auto stExhaust = planet::equilibrateElevationAndWater(
            pExhaust, nullptr, &w4, true, false, settleDetachedBasin(pExhaust), false, 1);
        require(stExhaust.converged && !stExhaust.coupledConverged && stExhaust.coupledWaterDeltaM > 1.0,
                "detached basin shift with exhausted budget must report coupledConverged=false even when inner solve converges");
        // (b) Adequate budget (maxHydroIters = 8): must take >1 pass (not stop on main-ocean check) and converge!
        planet::Planet pConv = pBasin;
        settleCalls = 0;
        const auto stConv = planet::equilibrateElevationAndWater(
            pConv, nullptr, &w4, true, false, settleDetachedBasin(pConv), false, 8);
        require(stConv.converged && stConv.coupledConverged && stConv.coupledWaterDeltaM < 0.5 && settleCalls >= 2,
                "detached basin closure must iterate until local water loads converge (< 0.5 m)");

        // Verify connected-ocean stored-depth redistribution (unchanged seaLevel & oceanWet, +-20 m depth shift
        // altering surfaceOverburden into columnLoadAt, Green & Ringwood 1967):
        int oA = -1, oB = -1;
        for (int i = 0; i < pSnow.grid->cells; ++i) {
            if (pSnow.ocean.oceanWet[size_t(i)] != 0 && pSnow.ocean.marineCellM3[size_t(i)] > 100.0 * pSnow.grid->area[size_t(i)]) {
                if (oA < 0) oA = i; else if (oB < 0) { oB = i; break; }
            }
        }
        require(oA >= 0 && oB >= 0, "wet planet must have two submerged connected-ocean cells");
        planet::Planet pConn = pSnow;
        const double oaA = pConn.grid->area[size_t(oA)], oaB = pConn.grid->area[size_t(oB)];
        int connCalls = 0;
        const auto settleConnectedDepthShift = [&](planet::Planet& target) {
            return [&](bool) {
                ++connCalls;
                if (connCalls == 1) {
                    // Fixed seaLevel & oceanWet, opposite +-20 m stored depth shift on two connected-ocean cells.
                    target.ocean.marineCellM3[size_t(oA)] = std::max(0.0, target.ocean.marineCellM3[size_t(oA)] - 20.0 * oaA);
                    target.ocean.marineCellM3[size_t(oB)] += 20.0 * oaB;
                }
            };
        };
        planet::Planet pConnExhaust = pConn;
        connCalls = 0;
        const auto stConnEx = planet::equilibrateElevationAndWater(
            pConnExhaust, nullptr, &w4, true, false, settleConnectedDepthShift(pConnExhaust), false, 1);
        require(stConnEx.converged && !stConnEx.coupledConverged && stConnEx.coupledWaterDeltaM >= 15.0,
                "connected-ocean stored-depth shift with fixed seaLevel/oceanWet must be caught by coupled residual");
        planet::Planet pConnConv = pConn;
        connCalls = 0;
        const auto stConnConv = planet::equilibrateElevationAndWater(
            pConnConv, nullptr, &w4, true, false, settleConnectedDepthShift(pConnConv), false, 4);
        require(stConnConv.converged && stConnConv.coupledConverged && stConnConv.coupledWaterDeltaM < 0.5 && connCalls >= 2,
                "connected-ocean depth shift must iterate until overburden water depths converge");

        // Verify wet-to-dry last-liquid-water crust-hydration transition through commit (no impact):
        // draining the final shallow sea into empty sediment pores must solve dry flexure against updated crust/water!
        planet::Planet pDryOut = base;
        double tinyOcean = 0.0;
        const bool hasAlt = pDryOut.crust.alteredCrust.size() == size_t(pDryOut.grid->cells);
        for (size_t i = 0; i < size_t(pDryOut.grid->cells); ++i) {
            const double area = pDryOut.grid->area[i];
            if (hasAlt) {
                const double oldPore = pDryOut.crust.alteredCrust[i].sedimentPoreWater;
                pDryOut.crust.alteredCrust[i].sedimentPoreWater = 0.0;
                pDryOut.ledger.boundWater = std::max(0.0, pDryOut.ledger.boundWater - oldPore);
                pDryOut.ledger.waterInventory = std::max(0.0, pDryOut.ledger.waterInventory - oldPore);
            }
            if (pDryOut.ocean.marineCellM3[i] > 0.0) {
                const double keep = std::min(pDryOut.ocean.marineCellM3[i], 0.05 * area); // shallow sea (< sediment pore capacity)
                pDryOut.ledger.waterInventory -= (pDryOut.ocean.marineCellM3[i] - keep);
                pDryOut.ocean.marineCellM3[i] = keep;
                tinyOcean += keep;
            }
            if (pDryOut.hydrology.freshwaterCellM3[i] > 0.0) {
                pDryOut.ledger.waterInventory -= pDryOut.hydrology.freshwaterCellM3[i];
                pDryOut.hydrology.freshwaterCellM3[i] = 0.0;
            }
            // Conservatively convert 500 m of local basalt into basaltSediment so every basin cell has ample pore capacity.
            const double convBas = std::min(pDryOut.crust.basalt[i] * 0.25, 500.0 * area);
            if (convBas > 0.0) { pDryOut.crust.basalt[i] -= convBas; pDryOut.crust.basaltSediment[i] += convBas; }
        }
        pDryOut.ocean.surfaceWater = tinyOcean;
        pDryOut.hydrology.freshwaterVolume = 0.0;
        const auto dryOutPlan = planet::compileGeologyPipeline({{"impacts", "tectonics", "mantle", "magmatism", "fluvial", "coast", "aeolian"}});
        require(dryOutPlan.valid, "hydration dry-out ablation plan must compile");
        const auto stDry = planet::stepSingleGeologyWithPipeline(pDryOut, 3.5e6, dryOutPlan, nullptr, &w4);
        if (!(stDry.committed && pDryOut.ocean.surfaceWater <= 1.0)) {
            std::cerr << "  [debug dryOut] committed=" << stDry.committed
                      << " reason=" << planet::geologyFailureReasonLabel(stDry.reason)
                      << " hydroDelta=" << stDry.lastHydroCoupledDeltaM
                      << " tinyOcean=" << tinyOcean
                      << " surfAfter=" << pDryOut.ocean.surfaceWater << "\n";
        }
        require(stDry.committed && pDryOut.ocean.surfaceWater <= 1.0,
                "wet-to-dry crust-hydration transition must commit cleanly with zero remaining surface water");
        const auto dryElevBefore = pDryOut.topography.elevation;
        planet::Planet pDryCheck = pDryOut;
        const auto flDry = isostasy::updateElevation(planet::planetElevationContext(pDryCheck), &w4);
        double maxDryDrift = 0.0;
        for (size_t i = 0; i < dryElevBefore.size(); ++i)
            maxDryDrift = std::max(maxDryDrift, std::abs(double(pDryCheck.topography.elevation[i]) - double(dryElevBefore[i])));
        require(flDry.converged && maxDryDrift <= 1.0,
                "wet-to-dry hydration commit must already be equilibrated with dry restoring buoyancy & altered sediment density");

        // Verify distinct HydroIsostaticDidNotConverge failure reason vs inner FlexureDidNotConverge.
        require(std::string(planet::geologyFailureReasonLabel(planet::GeologyFailureReason::HydroIsostaticDidNotConverge))
                != std::string(planet::geologyFailureReasonLabel(planet::GeologyFailureReason::FlexureDidNotConverge)),
                "HydroIsostaticDidNotConverge must have a distinct diagnostic label from FlexureDidNotConverge");
    }

    // 5. Process-node ablation conservation gate (<= 1e-12 across every Process group).
    const std::vector<std::string> disableGroups{
        "aeolian", "coast", "fluvial", "impacts", "blackShale", "landform", "crustWater", "tectonics", "mantle", "magmatism"
    };
    for (const std::string& grp : disableGroups) {
        const auto plan = planet::compileGeologyPipeline({{grp}});
        require(plan.valid, "process ablation plan must compile");
        planet::Planet p = base;
        const auto st = planet::stepSingleGeologyWithPipeline(p, 3.5e6, plan, nullptr, &w4);
        require(st.committed, ("step must commit with disabled " + grp).c_str());
        checkConservation(p, ("disable:" + grp).c_str());
    }

    // 4. TerrainBreakdown layer-sum identity (<= 1e-9 m) & zero-side-effect parity against nullptr.
    planet::publishPlanetSurface(refPlanet, &w4);
    const auto tctx = planet::planetTerrainContext(refPlanet);
    double maxSumErr = 0.0;
    for (int k = 0; k < 64; ++k) {
        const double z = -0.95 + 1.9 * (double(k) / 63.0);
        const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        const double phi = double(k) * 2.399963229728653;
        const geometry::Vec3 u{r * std::cos(phi), r * std::sin(phi), z};
        terrain::TerrainBreakdown bd{};
        const auto colWith = terrain::sampleTerrain(tctx, u, nullptr, 0.0, &bd);
        const auto colPlain = terrain::sampleTerrain(tctx, u, nullptr, 0.0, nullptr);
        require(colWith.ground == colPlain.ground && colWith.rock == colPlain.rock
                && colWith.cover == colPlain.cover && colWith.surface == colPlain.surface,
                "TerrainBreakdown must not alter TerrainColumn evaluation");
        const double layerSum = bd.macroElevationM + bd.landformDFelsicM + bd.landformDBasaltM
                              + bd.landformDCoverM + bd.impactOffsetM + bd.glacierIceM + bd.volcanicDepositOffsetM;
        const double err = std::abs(layerSum - bd.finalGroundM);
        maxSumErr = std::max(maxSumErr, err);
        require(err <= 1e-9, "TerrainBreakdown layer sum must match finalGroundM within 1e-9 m");
        require(std::isfinite(bd.dominantCellElevM) && std::isfinite(bd.triAiryM),
                "TerrainBreakdown must populate matched-support dominantCellElevM and triAiryM");
    }
    std::cout << "  [MR-8] GeologyPipelineContracts PASS (34 nodes, subStages=" << obs4.subStages.size()
              << ", maxLfSubDelta=" << obs4.maxLandformSubstageAbsDeltaM << " m, 10 process ablations <=1e-12, 1v4 bit-exact, maxBreakdownErr=" << maxSumErr << " m)\n";
}

void testCliArgumentsAndStagedLandformSampling() {
    auto parseArgs = [](std::initializer_list<const char*> toks) {
        std::vector<std::string> storage(toks.begin(), toks.end());
        std::vector<char*> argv;
        for (auto& s : storage) argv.push_back(s.data());
        return Arguments(int(argv.size()), argv.data());
    };
    const Arguments aEq = parseArgs({"terra", "trace", "--disable=coast", "--at=-15.5,-120.25", "--json"});
    require(aEq.text("disable", "") == "coast" && aEq.text("at", "") == "-15.5,-120.25" && aEq.has("json"),
            "Arguments parses --disable=coast, negative --at=..., and --json");
    const Arguments aRep = parseArgs({"terra", "trace", "--disable", "coast", "--disable=aeolian", "--at", "-15.5,-120.25"});
    require(aRep.text("disable", "") == "coast,aeolian" && aRep.text("at", "") == "-15.5,-120.25",
            "Arguments joins repeated --disable flags and parses negative --at space-separated values");
    const Arguments aEmptyCk = parseArgs({"terra", "probe", "--checkpoint=", "--at", "0,0"});
    require(aEmptyCk.has("checkpoint") && aEmptyCk.text("checkpoint", "").empty(),
            "Arguments preserves empty --checkpoint= for fail-closed rejection");

    // Verify sampleCellForensic reads live relief on an unfinalized staged Landform whose `active` mask is still all-zero,
    // AND distinguishes two distinct positions inside the SAME tectonic cell when only one intersects a fine-grid feature.
    planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec{2, 2, 4});
    landform::Landform staged{};
    staged.grid = grid::makeDetailGrid(p.grid, 4);
    staged.active.assign(size_t(p.grid->cells), 0); // all zero (pre-placeRegionalExchange state)
    staged.relief.assign(staged.grid->centre.size(), {10.0f, 5.0f, 2.5f, 0.0f});
    const auto liveSample = forensic::sampleCellForensic(p, 0, p.grid->centre[0], &staged);
    require(std::abs(liveSample.landformReliefM - 17.5) <= 1e-4,
            "sampleCellForensic must interpolate stagedLandform relief even before active mask is set");

    // Pick two fine vertices owned by the same coarse cell 0 (vertex A gets a +120 m feature, vertex B stays 0 m).
    const int32_t begin0 = staged.grid->ownerOffsets[0];
    const int32_t end0 = staged.grid->ownerOffsets[1];
    require(end0 - begin0 >= 2, "detail grid cell 0 must own multiple fine vertices");
    const int32_t vA = staged.grid->ownedVertices[size_t(begin0)];
    int32_t vB = staged.grid->ownedVertices[size_t(begin0 + 1)];
    for (int32_t k = begin0; k < end0; ++k) {
        const int32_t v = staged.grid->ownedVertices[size_t(k)];
        if (geometry::dot(staged.grid->centre[size_t(v)], staged.grid->centre[size_t(vA)])
            < geometry::dot(staged.grid->centre[size_t(vB)], staged.grid->centre[size_t(vA)])) vB = v;
    }
    staged.relief.assign(staged.grid->centre.size(), {0.0f, 0.0f, 0.0f, 0.0f});
    staged.relief[size_t(vA)] = {120.0f, 0.0f, 0.0f, 0.0f};
    const geometry::Vec3 uA = staged.grid->centre[size_t(vA)];
    const geometry::Vec3 uB = staged.grid->centre[size_t(vB)];
    require(grid::locateCellUnit(*p.grid, uA) == 0 && grid::locateCellUnit(*p.grid, uB) == 0,
            "both test points must lie inside coarse tectonic cell 0");
    const auto sA = forensic::sampleCellForensic(p, 0, uA, &staged);
    const auto sB = forensic::sampleCellForensic(p, 0, uB, &staged);
    require(sA.landformReliefM > 80.0 && sB.landformReliefM < 10.0,
            "two positions in the same tectonic cell must sample distinct fine-grid relief at their actual coordinates");

    // Verify unindexed staged channel cut attribution for both a NEW cut and a MOVED cut:
    // channel depth must register under `landform.evolveChannels` (before `indexChannels`) and zero under `reconcile`.
    auto makeCutAt = [](geometry::Vec3 center, double depthM) {
        const geometry::Vec3 up = geometry::normalized(center);
        const geometry::Vec3 ref = std::abs(up.z) < 0.9 ? geometry::Vec3{0, 0, 1} : geometry::Vec3{1, 0, 0};
        const geometry::Vec3 east = geometry::normalized(geometry::cross(ref, up));
        const geometry::Vec3 north = geometry::cross(up, east);
        const double ang = 0.008; // ~50 km span, localized around one fine vertex inside cell 0
        channels::Channel c{};
        c.rim = {
            geometry::normalized(up + north * ang),
            geometry::normalized(up - north * ang),
            geometry::normalized(up - east * ang),
            geometry::normalized(up + east * ang),
        };
        c.fraction = {0.2, 0.2};
        c.depthM = {depthM, 0.0, 0.0, 0.0};
        return c;
    };
    const auto runChannelStep = [&](forensic::TraceObserver& obs, const std::shared_ptr<channels::Channels>& newCh) {
        obs.onAttemptBegin(p, 1.0e6, 0);
        planet::GeologyNodeEvent evEv{"landform.evolveChannels", "landform.advance", planet::GeologyNodeKind::Process, true, true, 0, 1.0e6, -1, &staged};
        obs.beforeNode(p, evEv);
        staged.channels = newCh; // unindexed: supported.empty() == true
        obs.afterNode(p, evEv);
        planet::GeologyNodeEvent evRec{"landform.reconcile", "landform.advance", planet::GeologyNodeKind::Process, true, true, 0, 1.0e6, -1, &staged};
        obs.beforeNode(p, evRec);
        if (newCh) channels::indexChannels(*p.grid, *newCh);
        obs.afterNode(p, evRec);
        obs.onAttemptEnd(p, true);
    };
    staged.relief.assign(staged.grid->centre.size(), {0.0f, 0.0f, 0.0f, 0.0f});
    staged.channels.reset();
    forensic::TraceObserver chObs;
    chObs.eulerCell = 0; chObs.eulerU = uA;
    chObs.lagCell = 0; chObs.lagU = uB;
    auto chNew = std::make_shared<channels::Channels>();
    chNew->cuts.push_back(makeCutAt(uA, 20.0));
    runChannelStep(chObs, chNew);
    require(chObs.accum.at("landform.evolveChannels").eulDChannelM < -10.0
            && std::abs(chObs.accum.at("landform.evolveChannels").lagDChannelM) < 1e-6,
            "new unindexed channel cut must attribute to evolveChannels at uA (and 0 at uB in same cell)");
    require(std::abs(chObs.accum.at("landform.reconcile").eulDChannelM) < 1e-6,
            "indexing unchanged cut in reconcile must record zero channel delta");

    // Now MOVE the cut from uA to uB (still unindexed at evolveChannels end, indexed at reconcile):
    forensic::TraceObserver moveObs;
    moveObs.eulerCell = 0; moveObs.eulerU = uA;
    moveObs.lagCell = 0; moveObs.lagU = uB;
    auto chMoved = std::make_shared<channels::Channels>();
    chMoved->cuts.push_back(makeCutAt(uB, 20.0));
    runChannelStep(moveObs, chMoved);
    require(moveObs.accum.at("landform.evolveChannels").eulDChannelM > 10.0
            && moveObs.accum.at("landform.evolveChannels").lagDChannelM < -10.0,
            "moved unindexed cut must register removal at uA and new incision at uB under evolveChannels");
    require(std::abs(moveObs.accum.at("landform.reconcile").eulDChannelM) < 1e-6
            && std::abs(moveObs.accum.at("landform.reconcile").lagDChannelM) < 1e-6,
            "reconcile must not record fictitious infill or re-excavation when indexing moved cut");

    // Verify basalt-only, felsic-sediment-only, and basaltic-sediment-only stages pass per-commit timeline filter and Lagrangian accounting.
    forensic::TraceObserver matObs;
    matObs.eulerCell = 0; matObs.eulerU = uA;
    matObs.lagCell = 0; matObs.lagU = uA;
    const double cellAreaKm = p.grid->area[0] * 1000.0;
    matObs.onAttemptBegin(p, 1.0e6, 0);
    {
        planet::GeologyNodeEvent evB{"magmatism.heatPipes", "tectonics_phase", planet::GeologyNodeKind::Process, false, true, 0, 1.0e6, -1, nullptr};
        matObs.beforeNode(p, evB);
        p.crust.basalt[0] += 0.25 * cellAreaKm;
        matObs.afterNode(p, evB);
        planet::GeologyNodeEvent evS{"aeolian.transportDry", "surface_dry", planet::GeologyNodeKind::Process, false, true, 0, 1.0e6, -1, nullptr};
        matObs.beforeNode(p, evS);
        p.crust.sediment[0] += 0.125 * cellAreaKm;
        matObs.afterNode(p, evS);
        planet::GeologyNodeEvent evBS{"coast.erodeCoasts", "surface_wet_land", planet::GeologyNodeKind::Process, false, true, 0, 1.0e6, -1, nullptr};
        matObs.beforeNode(p, evBS);
        p.crust.basaltSediment[0] += 0.15 * cellAreaKm;
        matObs.afterNode(p, evBS);
    }
    matObs.onAttemptEnd(p, true);
    require(matObs.lastStepStages.size() == 3
            && std::abs(matObs.lastStepStages[0].eulDBasaltKm - 0.25) < 1e-6
            && std::abs(matObs.lastStepStages[1].eulDSedKm - 0.125) < 1e-6
            && std::abs(matObs.lastStepStages[2].eulDBasaltSedKm - 0.15) < 1e-6
            && std::abs(matObs.accum.at("coast.erodeCoasts").lagDBasaltSedKm - 0.15) < 1e-6,
            "basalt-only, felsic-sediment-only, and basaltic-sediment-only stages must be retained with exact deltas");
    forensic::TransportDelta td{};
    td.add(forensic::sampleCellForensic(p, 1, p.grid->centre[1]), forensic::sampleCellForensic(p, 0, p.grid->centre[0]));
    require(td.dBasaltSedKm > 0.14, "TransportDelta must account for basaltic sediment cell-shift transport");

    // Verify raw cadence checkpoint vs published exact-hit vs zero-commit forward seek (preserving pendingYears).
    planet::Planet pBase = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec{2, 2, 4});
    require(planet::hasPublishedSurface(pBase) && pBase.publishedSurfaceAgeYears == 0.0,
            "fresh evolvePlanet(t=0) must mark publishedSurfaceAgeYears == 0");
    planet::Planet pRaw = pBase;
    pRaw.time = 5.0e6;
    const auto rawRt = planet::deserializePlanet(planet::serializePlanet(pRaw));
    require(rawRt.has_value() && !planet::hasPublishedSurface(*rawRt),
            "raw cadence checkpoint with stale publishedSurfaceAgeYears must NOT report hasPublishedSurface");
    planet::Planet pRawPub = *rawRt;
    planet::publishSurfaceForSeek(pRawPub, false, 0.0, true);
    require(planet::hasPublishedSurface(pRawPub) && pRawPub.publishedSurfaceAgeYears == 5.0e6,
            "publishSurfaceForSeek must publish stale raw cadence checkpoint and stamp publishedSurfaceAgeYears");

    planet::Planet pExact = pRawPub;
    pExact.ocean.seaSurfaceTemp[0] = 311.25f;
    pExact.nextStepYears = 3.5e6;
    const auto exactRt = planet::deserializePlanet(planet::serializePlanet(pExact));
    require(exactRt.has_value() && planet::hasPublishedSurface(*exactRt),
            "published checkpoint round-trip must retain publishedSurfaceAgeYears == time");
    // Forward seek between steps (0 commits): pendingYears must match seekPlanet rather than being wiped.
    const double betweenTarget = pExact.time + 1.0e6;
    const planet::Planet gameSeek = planet::seekPlanet(*exactRt, betweenTarget);
    planet::Planet probeSeek = *exactRt;
    double elapsed = 0.0;
    const bool probeChanged = planet::advanceGeology(probeSeek, betweenTarget, nullptr, {}, nullptr, &elapsed);
    planet::publishSurfaceForSeek(probeSeek, probeChanged, elapsed, false);
    require(!probeChanged && std::abs(probeSeek.pendingYears - 1.0e6) < 1.0
            && std::abs(probeSeek.pendingYears - gameSeek.pendingYears) < 1.0
            && probeSeek.ocean.seaSurfaceTemp[0] == 311.25f,
            "zero-commit forward probe must preserve inter-step pendingYears identically to seekPlanet");
    // Genuine exact hit clears stale pendingYears while preserving the published surface.
    planet::Planet pExactAfter = probeSeek;
    planet::publishSurfaceForSeek(pExactAfter, false, 0.0, true);
    require(pExactAfter.pendingYears == 0.0 && pExactAfter.ocean.seaSurfaceTemp[0] == 311.25f,
            "exact-hit publishSurfaceForSeek must clear stale pendingYears while preserving published surface");

    // Verify v35 upgrade cache fails closed with actionable error instead of silent t=0 full replay.
    namespace fs = std::filesystem;
    const fs::path legacyDir = fs::path(".out") / "tmp_mr8_v35_cache";
    std::error_code ec;
    fs::remove_all(legacyDir, ec);
    {
        std::vector<uint8_t> fakeV35(64, 0);
        std::memcpy(fakeV35.data(), "DRVC", 4);
        const uint32_t oldSchema = 35u, phys = planet::PhysicsModelVersion;
        const uint64_t seed42 = 42u;
        std::memcpy(fakeV35.data() + 4, &oldSchema, 4);
        std::memcpy(fakeV35.data() + 8, &phys, 4);
        std::memcpy(fakeV35.data() + 12, &seed42, 8);
        require(forensic::writeBytes(legacyDir / "v35_p19" / "s42_y100000000.drvc", fakeV35), "write synthetic v35 file");
        const std::string dirStr = legacyDir.string();
        const Arguments aLegacy = parseArgs({"terra", "probe", "--seed", "42", "--age", "1e8", "--checkpoint-dir", dirStr.c_str()});
        std::string errMsg;
        const auto res = forensic::resolvePlanetForForensics(aLegacy, 1.0e8, nullptr, errMsg);
        require(!res.has_value() && errMsg.find("v35") != std::string::npos && errMsg.find("--fresh") != std::string::npos,
                "v35-only upgrade cache must fail closed with actionable v35 + --fresh message instead of silent replay");

        // Verify empty cache with lookup age == 0 (e.g. trace --to 4e7 with 50 Myr default window) also fails closed without --fresh!
        const fs::path emptyDir = legacyDir / "empty";
        fs::create_directories(emptyDir, ec);
        const std::string emptyStr = emptyDir.string();
        const Arguments aZeroStart = parseArgs({"terra", "trace", "--seed", "42", "--to", "4e7", "--checkpoint-dir", emptyStr.c_str()});
        errMsg.clear();
        const auto resZero = forensic::resolvePlanetForForensics(aZeroStart, 0.0, nullptr, errMsg);
        require(!resZero.has_value() && errMsg.find("--fresh") != std::string::npos,
                "empty cache with implicit zero start age must fail closed until --fresh/--no-checkpoint is passed");

        // Verify previous same-schema physicsModelVersion (PhysicsModelVersion - 1 vs current) fails normal load,
        // and stale replay retains its stale physicsModelVersion so normal loader still rejects saved output.
        const uint32_t prevPhys = planet::PhysicsModelVersion - 1u;
        const auto staleBytes = planet::serializePlanet(pExact, prevPhys);
        const auto normLoad = planet::loadCheckpoint(staleBytes);
        require(normLoad.status == planet::CheckpointStatus::PhysicsModelMismatch && !planet::deserializePlanet(staleBytes).has_value(),
                "previous same-schema physicsModelVersion must fail normal loadCheckpoint/deserializePlanet");
        const auto staleLoad = planet::loadCheckpoint(staleBytes, nullptr, prevPhys);
        require(staleLoad.status == planet::CheckpointStatus::Ok && staleLoad.planet.has_value(),
                "explicit stale physics load succeeds for CLI dev replay");
        const auto resavedStale = planet::serializePlanet(*staleLoad.planet, prevPhys);
        require(planet::loadCheckpoint(resavedStale).status == planet::CheckpointStatus::PhysicsModelMismatch,
                "resaved stale-physics replay checkpoint must remain rejected by normal loader");
    }
    fs::remove_all(legacyDir, ec);
}

} // namespace

void testGeologyPipelineContracts() {
    testContractVerifier();
    testCliArgumentsAndStagedLandformSampling();
    testBitExactAndSubStagesAndAblation();
}
