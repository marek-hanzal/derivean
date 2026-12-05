#include "carbon/fn/Carbon.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/GeologyPipeline.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "tectonics/fn/Crust.hpp"
#include "terrain/fn/Terrain.hpp"

#include <cmath>
#include <cstdio>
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

    void beforeNode(const planet::Planet&, const planet::GeologyNodeEvent&) noexcept override {}
    void afterNode(const planet::Planet&, const planet::GeologyNodeEvent& ev) noexcept override {
        if (!ev.executed) return;
        executedIds.emplace_back(ev.nodeId);
        if (ev.isSubStage) subStages.emplace(ev.nodeId);
        else ++topLevelCount;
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
    require(def.nodes.size() == 31, "canonical pipeline must have 31 nodes");
    require(!planet::formatGeologyPipeline(def, false).empty(), "text dump must be non-empty");
    require(planet::formatGeologyPipeline(def, true).find("flowchart TD") == 0, "mermaid dump must start with flowchart TD");

    // 1. Cycle rejection (A -> B -> A)
    const std::vector<planet::GeologyNodeSpec> cyclic{
        {"a", "g", K::Process, B::Always, F::Crust, F::Crust, {"b"}, false, false, false},
        {"b", "g", K::Process, B::Always, F::Crust, F::Crust, {"a"}, false, false, false},
    };
    require(!planet::validateGeologyPipeline(cyclic).valid, "cyclic graph must be rejected");

    // 2. Order violation (child listed before dependency)
    const std::vector<planet::GeologyNodeSpec> badOrder{
        {"child", "g", K::Process, B::Always, F::Crust, F::Crust, {"parent"}, false, false, false},
        {"parent", "g", K::Process, B::Always, F::Crust, F::Crust, {}, false, false, false},
    };
    require(!planet::validateGeologyPipeline(badOrder).valid, "out-of-order dependency must be rejected");

    // 3. Equilibration invariant violation (crust mutation -> elevation read without equilibration)
    const std::vector<planet::GeologyNodeSpec> unequilibrated{
        {"writer", "g", K::Process, B::Always, F::Crust, F::Crust, {}, true, false, false},
        {"reader", "g", K::Boundary, B::Always, F::Elevation, F::Climate, {"writer"}, false, false, true},
    };
    require(!planet::validateGeologyPipeline(unequilibrated).valid, "missing equilibration barrier must be rejected");

    // 4. Equilibration barrier satisfies invariant
    const std::vector<planet::GeologyNodeSpec> equilibrated{
        {"writer", "g", K::Process, B::Always, F::Crust, F::Crust, {}, true, false, false},
        {"eq", "g", K::Equilibration, B::Always, F::Crust, F::Elevation, {"writer"}, false, true, false},
        {"reader", "g", K::Boundary, B::Always, F::Elevation, F::Climate, {"eq"}, false, false, true},
    };
    require(planet::validateGeologyPipeline(equilibrated).valid, "equilibrated pipeline must validate");

    // 5. Reject disabling Equilibration or Boundary nodes or unknown names
    require(!planet::compileGeologyPipeline({{"equilibrate.postTectonics"}}).valid, "disabling Equilibration must fail");
    require(!planet::compileGeologyPipeline({{"carbon.step"}}).valid, "disabling Boundary must fail");
    require(!planet::compileGeologyPipeline({{"nonexistent.node"}}).valid, "disabling unknown node must fail");

    // 6. Accept valid Process disables & aliases
    const auto dis = planet::compileGeologyPipeline({{"aeolian", "coast", "impacts"}});
    require(dis.valid && dis.canonical, "valid Process disable aliases must compile and be canonical");
    require(!dis.isEnabled("aeolian.transportWet") && !dis.isEnabled("aeolian.transportDry"), "aeolian alias disables both");
    require(!dis.isEnabled("coast.erodeCoasts") && !dis.isEnabled("impacts.step"), "coast & impacts disabled");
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
        require(robs.committedNodes > 0 && robs.committedNodes <= 31, "committed attempt records single-step nodes only");
        checkConservation(pRetry, "retry-committed");
    }

    // 5. Process-node ablation conservation gate (<= 1e-12 across every Process group).
    const std::vector<std::string> disableGroups{
        "aeolian", "coast", "fluvial", "impacts", "landform", "crustWater", "tectonics", "mantle", "magmatism"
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
    }
    std::cout << "  [MR-8] GeologyPipelineContracts PASS (31 nodes, subStages=" << obs4.subStages.size()
              << ", 9 process ablations <=1e-12, 1v4 bit-exact, maxBreakdownErr=" << maxSumErr << " m)\n";
}

} // namespace

void testGeologyPipelineContracts() {
    testContractVerifier();
    testBitExactAndSubStagesAndAblation();
}
