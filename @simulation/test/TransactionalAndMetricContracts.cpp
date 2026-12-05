// MR-4 (#63) Contract Suite:
// - Double-buffered whole-Planet transactional staging & rollback (verified via Planet::operator==)
// - Retry halving, permanent failure (maxRetryHalvings / minDtYears), cooperative cancel during retry
// - FlexuralSolver non-convergence & non-finite terrain guard rollback
// - Caller failure policies for seekPlanet/evolvePlanet (checkpoint-valid halt) & advanceWorld (live weather continues)
// - Elimination of silent crust-transport CFL cap (substeps > 16 allowed up to 128; abort > 128 for halving)
// - Smooth Bingham yield-knee stabilization & L6 (~111 km) 2D thin-sheet cratonic stability + 1v4 bit-exactness
// - Pure SI SubductionShadow across L5 & L6 + 40 km ImpactExcavation centre-vs-edge conservation across L4/L5/L6
#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "impacts/fn/Impacts.hpp"
#include "isostasy/fn/FlexuralMultigrid.hpp"
#include "isostasy/fn/FlexuralSolver.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/TransactionalStep.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "rheology/fn/LidMomentum.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "rheology/fn/RheologyInternal.hpp"
#include "rheology/type/LidMomentumState.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/constant/Weather.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::rheology {
double solveCappedDuctileViscosity(double rate, double inverseRate, double cap, double yield,
                                   double etaDiff, double etaDislRef, double etaQuartzRef,
                                   double dislStrainFactor, double quartzRoot4);
} // namespace derivean::rheology

namespace {

using namespace derivean;

void require(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "FAIL [TransactionalAndMetricContracts]: " << msg << "\n";
        std::exit(1);
    }
}

bool planetsEqualIgnoringStatus(const planet::Planet& a, const planet::Planet& b) {
    planet::Planet ca = a;
    planet::Planet cb = b;
    ca.lastGeologyStatus = {};
    cb.lastGeologyStatus = {};
    ca.faultInjection.reset();
    cb.faultInjection.reset();
    return ca == cb;
}

void testTransactionalRollbackAndPolicies() {
    planet::Planet base = planet::evolvePlanet(42, 15.0e6, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    const double dt = 1.0e6;

    // (a) First attempt fails (rheology) -> bit-identical rollback -> dt/2 succeeds & matches direct dt/2 bit-exactly.
    {
        planet::Planet retried = base;
        retried.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::RheologyNonConvergent, 1});
        planet::GeologicalStepBuffers bufA;
        const auto st = planet::commitTransactionalStep(retried, dt, nullptr, bufA, nullptr);
        require(st.committed && st.reason == planet::GeologyFailureReason::None
                && st.retriesUsed == 1 && st.committedDtYears == 0.5 * dt
                && retried.time == base.time + 0.5 * dt,
                "(a) single rheology failure rolls back and commits cleanly at dt/2");

        planet::Planet direct = base;
        planet::GeologicalStepBuffers bufB;
        const auto stDirect = planet::commitTransactionalStep(direct, 0.5 * dt, nullptr, bufB, nullptr);
        require(stDirect.committed && stDirect.retriesUsed == 0,
                "(a) direct clean dt/2 step commits without retry");
        require(planetsEqualIgnoringStatus(retried, direct),
                "(a) retried dt/2 commit is bit-identical via Planet::operator== to clean direct dt/2 commit (zero rollback residue)");
    }

    // (b1) Permanent failure hitting maxRetryHalvings preserves last valid Planet bit-identically.
    {
        planet::Planet p = base;
        p.geologyPolicy = {.minDtYears = 1.0, .maxRetryHalvings = 2};
        const planet::Planet before = p;
        p.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::RheologyNonConvergent, -1});
        planet::GeologicalStepBuffers buf;
        const auto st = planet::commitTransactionalStep(p, dt, nullptr, buf, nullptr);
        require(!st.committed && st.reason == planet::GeologyFailureReason::RheologyDidNotConverge
                && st.retriesUsed == 2 && st.committedDtYears == 0.0
                && p.lastGeologyStatus == st,
                "(b1) permanent rheology failure stops at maxRetryHalvings with explicit status");
        require(planetsEqualIgnoringStatus(p, before),
                "(b1) permanent failure leaves whole Planet bit-identical via operator==");
    }

    // (b2) Permanent failure hitting minDtYears floor immediately preserves Planet bit-identically.
    {
        planet::Planet p = base;
        p.geologyPolicy = {.minDtYears = 0.6 * dt, .maxRetryHalvings = 6};
        const planet::Planet before = p;
        p.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::CrustCflExhausted, -1});
        planet::GeologicalStepBuffers buf;
        const auto st = planet::commitTransactionalStep(p, dt, nullptr, buf, nullptr);
        require(!st.committed && st.reason == planet::GeologyFailureReason::CrustCflExhausted
                && st.retriesUsed == 0 && st.lastAttemptDtYears == dt,
                "(b2) minDtYears floor stops halving immediately with explicit CrustCflExhausted reason");
        require(planetsEqualIgnoringStatus(p, before),
                "(b2) minDtYears exhaustion leaves whole Planet bit-identical via operator==");
    }

    // (c) Cooperative cancellation before attempt 0 AND mid-retry (after attempt 0 fails, before dt/2 retry)
    //     both roll back cleanly with zero partial mutation.
    {
        planet::Planet p = base;
        std::atomic<bool> cancel{true};
        planet::GeologicalStepBuffers buf;
        const auto st = planet::commitTransactionalStep(p, dt, nullptr, buf, &cancel);
        require(!st.committed && st.reason == planet::GeologyFailureReason::Cancelled
                && st.retriesUsed == 0 && planetsEqualIgnoringStatus(p, base),
                "(c1) pre-attempt cooperative cancellation rolls back cleanly without mutating Planet");

        planet::Planet pMid = base;
        std::atomic<bool> midCancel{false};
        pMid.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::RheologyNonConvergent, -1, &midCancel});
        const auto stMid = planet::commitTransactionalStep(pMid, dt, nullptr, buf, &midCancel);
        require(!stMid.committed && stMid.reason == planet::GeologyFailureReason::Cancelled
                && stMid.retriesUsed == 1 && stMid.lastAttemptDtYears == 0.5 * dt
                && planetsEqualIgnoringStatus(pMid, base),
                "(c2) mid-retry cancellation aborts cleanly before dt/2 retry with bit-identical Planet rollback");
    }

    // (d) Unconverged / non-finite FlexuralSolver triggers rollback instead of writing bad terrain.
    {
        // Direct FlexuralSolver NaN guard:
        auto& flexWs = isostasy::flexWorkspace();
        const auto& g = *base.grid;
        const size_t n = size_t(g.cells);
        std::vector<double> sol(n, 0.0), rhs(n, 0.0), kNorm(n, 1.0), rig(n, 1.0e14);
        rhs[0] = std::numeric_limits<double>::quiet_NaN();
        const auto fSt = isostasy::solveFlexuralPlate(g, flexWs, sol, rhs, kNorm, rig, {}, false, nullptr);
        require(!fSt.converged, "(d1) FlexuralSolver reports converged=false on non-finite RHS");

        // Transactional FlexureNonConvergent (retryable then permanent):
        planet::Planet pFlex = base;
        pFlex.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::FlexureNonConvergent, 1});
        planet::GeologicalStepBuffers buf;
        const auto stRetry = planet::commitTransactionalStep(pFlex, dt, nullptr, buf, nullptr);
        require(stRetry.committed && stRetry.retriesUsed == 1,
                "(d2) single flexure non-convergence rolls back and succeeds on dt/2");

        planet::Planet pFlexFail = base;
        pFlexFail.geologyPolicy = {.minDtYears = 1.0, .maxRetryHalvings = 1};
        const planet::Planet beforeFlex = pFlexFail;
        pFlexFail.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::FlexureNonConvergent, -1});
        const auto stFail = planet::commitTransactionalStep(pFlexFail, dt, nullptr, buf, nullptr);
        require(!stFail.committed && stFail.reason == planet::GeologyFailureReason::FlexureDidNotConverge
                && planetsEqualIgnoringStatus(pFlexFail, beforeFlex),
                "(d3) permanent flexure non-convergence preserves Planet bit-identically");

        planet::Planet pNan = base;
        pNan.geologyPolicy = {.minDtYears = 1.0, .maxRetryHalvings = 1};
        const planet::Planet beforeNan = pNan;
        pNan.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::NonFiniteElevation, -1});
        const auto stNan = planet::commitTransactionalStep(pNan, dt, nullptr, buf, nullptr);
        require(!stNan.committed && stNan.reason == planet::GeologyFailureReason::NonFiniteState
                && planetsEqualIgnoringStatus(pNan, beforeNan),
                "(d4) non-finite elevation triggers rollback instead of writing NaN terrain");

        // Transactional GlaciologyNonConvergent (lastSolveConverged == false): retryable then permanent.
        planet::Planet pIceRetry = base;
        pIceRetry.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::GlaciologyNonConvergent, 1});
        const auto stIceRetry = planet::commitTransactionalStep(pIceRetry, dt, nullptr, buf, nullptr);
        require(stIceRetry.committed && stIceRetry.reason == planet::GeologyFailureReason::None
                && stIceRetry.retriesUsed == 1 && stIceRetry.committedDtYears == 0.5 * dt
                && pIceRetry.ice.lastSolveConverged,
                "(d5) single glaciology non-convergence rolls back and succeeds on dt/2");

        planet::Planet pIceDirect = base;
        planet::GeologicalStepBuffers bufIceDirect;
        const auto stIceDirect = planet::commitTransactionalStep(pIceDirect, 0.5 * dt, nullptr, bufIceDirect, nullptr);
        require(stIceDirect.committed && planetsEqualIgnoringStatus(pIceRetry, pIceDirect),
                "(d5) retried dt/2 commit after glaciology non-convergence is bit-identical to clean direct dt/2");

        planet::Planet pIceFail = base;
        pIceFail.geologyPolicy = {.minDtYears = 1.0, .maxRetryHalvings = 1};
        const planet::Planet beforeIce = pIceFail;
        pIceFail.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::GlaciologyNonConvergent, -1});
        const auto stIceFail = planet::commitTransactionalStep(pIceFail, dt, nullptr, buf, nullptr);
        require(!stIceFail.committed && stIceFail.reason == planet::GeologyFailureReason::GlaciologyDidNotConverge
                && pIceFail.ice.lastSolveConverged && planetsEqualIgnoringStatus(pIceFail, beforeIce),
                "(d6) permanent glaciology non-convergence rolls back and preserves Planet bit-identically");
    }

    // (e1) Caller policy: seekPlanet halts cleanly on permanent failure and stays checkpoint-valid.
    {
        planet::Planet p = base;
        p.geologyPolicy = {.minDtYears = 1.0, .maxRetryHalvings = 1};
        const planet::Planet beforeSeek = p;
        p.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::CrustCflExhausted, -1});
        planet::Planet out = planet::seekPlanet(p, p.time + 5.0e6);
        const auto meta = planet::planetMeta(out);
        require(!meta.lastGeologyStatus.committed
                && meta.lastGeologyStatus.reason == planet::GeologyFailureReason::CrustCflExhausted
                && out.time == base.time && planetsEqualIgnoringStatus(out, beforeSeek),
                "(e1) seekPlanet halts at last valid committed state on permanent failure");
        std::vector<uint8_t> bytes = planet::serializePlanet(out);
        const auto loaded = planet::loadCheckpoint(bytes);
        require(!bytes.empty() && loaded.status == planet::CheckpointStatus::Ok
                && loaded.planet && loaded.planet->time == base.time,
                "(e1) halted seekPlanet state remains checkpoint-valid");
        require(planet::CheckpointSchemaVersion >= 31u && planet::PhysicsModelVersion >= 15u,
                "(e1) CheckpointSchemaVersion >= 31 (double StratigraphicUnit::thicknessM) and PhysicsModelVersion >= 15");
        const auto staleV14 = planet::loadCheckpoint(planet::serializePlanet(out, 14u));
        require(staleV14.status == planet::CheckpointStatus::PhysicsModelMismatch && !staleV14.planet.has_value(),
                "(e1) prior v14 checkpoints are rejected cleanly with PhysicsModelMismatch");
    }

    // (e2) Caller policy: advanceWorld retains committed geology while live weather continues safely.
    {
        planet::Planet p = base;
        p.geologyPolicy = {.minDtYears = 1.0, .maxRetryHalvings = 1};
        planet::World w = planet::makeWorld(p, p.time, 21);
        const planet::Planet committedBefore = w.planet;
        const double originBefore = w.geologyOriginSeconds;
        const uint64_t revBefore = w.snapshotRevision;
        const double airBefore = w.air.timeSeconds;

        const double prevGeoBefore = w.previousGeologyTimeYears;
        w.planet.faultInjection = std::make_shared<planet::GeologyFaultInjection>(
            planet::GeologyFaultInjection{planet::GeologyFaultKind::RheologyNonConvergent, 10});
        // Force nextStepYears small so a geology commit triggers inside a 4-step weather window.
        w.planet.nextStepYears = 1.0e-4; // ~3155 s -> due before 4 weather steps (28800 s)
        const double targetShortSec = w.instant.seconds + 4.0 * weather::WeatherStepSeconds;
        const bool geoChanged = planet::advanceWorld(w, targetShortSec, 4);
        require(!geoChanged && !w.lastGeologyStatus.committed
                && w.lastGeologyStatus.reason == planet::GeologyFailureReason::RheologyDidNotConverge
                && w.geologyHalted && w.geologyHaltReason == planet::GeologyFailureReason::RheologyDidNotConverge,
                "(e2) advanceWorld surfaces permanent geology failure and latches geologyHalted");
        require(w.planet.faultInjection->remainingFailures == 9,
                "(e2) first failing advanceWorld attempts once before minDtYears floor halts");
        require(w.geologyOriginSeconds == originBefore && w.snapshotRevision == revBefore
                && w.previousGeologyTimeYears == prevGeoBefore && w.planet.time == committedBefore.time,
                "(e2) advanceWorld preserves geologyOriginSeconds, previousGeologyTimeYears, snapshotRevision, and Planet time");
        planet::Planet checkBefore = committedBefore;
        checkBefore.nextStepYears = 1.0e-4;
        require(planetsEqualIgnoringStatus(w.planet, checkBefore),
                "(e2) advanceWorld leaves committed Planet bit-identical on failure");
        require(w.air.timeSeconds > airBefore && std::isfinite(w.air.timeSeconds),
                "(e2) live SpectralAir weather continues safely against committed surface after geology failure");

        // Subsequent frames must NOT re-trigger failing geology retries while live weather continues smoothly.
        const double futureHorizon = targetShortSec + 100.0 * weather::WeatherStepSeconds;
        require(!planet::geologyCommitDueBefore(w, futureHorizon)
                && !std::isfinite(planet::nextGeologyCommitSeconds(w, futureHorizon)),
                "(e2) geologyCommitDueBefore/nextGeologyCommitSeconds report halted geology cleanly");
        const double airAfterCall1 = w.air.timeSeconds;
        const bool geoChanged2 = planet::advanceWorld(w, targetShortSec + 2.0 * weather::WeatherStepSeconds, 4);
        const double airAfterCall2 = w.air.timeSeconds;
        const bool geoChanged3 = planet::advanceWorld(w, targetShortSec + 4.0 * weather::WeatherStepSeconds, 4);
        require(!geoChanged2 && !geoChanged3 && w.geologyHalted
                && w.planet.faultInjection->remainingFailures == 9,
                "(e2) 2nd+ advanceWorld calls skip halted geology without re-running failing attempts");
        require(airAfterCall2 > airAfterCall1 && w.air.timeSeconds > airAfterCall2,
                "(e2) live SpectralAir continues advancing smoothly across halted subsequent advanceWorld calls");
        planet::resetGeologyHalt(w);
        require(!w.geologyHalted && w.geologyHaltReason == planet::GeologyFailureReason::None
                && w.geologyOriginSeconds >= w.air.timeSeconds && w.planet.pendingYears == 0.0,
                "(e2) resetGeologyHalt clears halt latch and rebases geologyOriginSeconds >= air.timeSeconds");
    }

    std::cout << "  [1] Transactional staging, rollback (operator==), flexure status, cancel & caller policies PASS\n";
}

void testCrustCflNoSilentCap() {
    planet::Planet p = planet::evolvePlanet(42, 20.0e6, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    const auto& g = *p.grid;
    // Choose a dt large enough to demand > 16 substeps (old silent cap) but <= 128, and one > 128.
    double maxOutRate = 0.0;
    for (int i = 0; i < g.cells; ++i) {
        double out = 0.0;
        for (uint8_t k = 0; k < g.degree[size_t(i)]; ++k) {
            const auto& e = g.edges[size_t(g.cellEdges[size_t(i)][k])];
            const geometry::Vec3 mid = normalized(g.centre[size_t(e.left)] + g.centre[size_t(e.right)]);
            const double vn = 0.5 * dot(p.lid.velocity[size_t(e.left)] + p.lid.velocity[size_t(e.right)], e.normal);
            const double outward = (e.left == i ? vn : -vn) * e.length;
            if (outward > 0.0) out += outward;
        }
        maxOutRate = std::max(maxOutRate, out / g.area[size_t(i)]);
    }
    require(maxOutRate > 0.0, "evolved L4 planet has positive plate outflow rate for CFL contract");

    // Moderate high CFL (> 16 substeps, <= 128): must lift past old 16 cap while maintaining outflow CFL <= 0.5!
    {
        planet::Planet pMod = p;
        // Scale dt so solved outflow demands ~24 substeps; first measure flux at a short 1 Myr solve.
        tectonics::TectonicsScratch sc;
        tectonics::solvePlateRheology(planet::planetTectonicsContext(pMod), 1.0e6, {}, nullptr, sc);
        double solvedOutRate = 0.0;
        for (int i = 0; i < g.cells; ++i) {
            double out = 0.0;
            for (uint8_t k = 0; k < g.degree[size_t(i)]; ++k) {
                const int e = g.cellEdges[size_t(i)][k];
                const double outward = g.edges[size_t(e)].left == i ? sc.plate.flow.flux[size_t(e)] : -sc.plate.flow.flux[size_t(e)];
                if (outward > 0.0) out += outward;
            }
            solvedOutRate = std::max(solvedOutRate, out / g.area[size_t(i)]);
        }
        require(solvedOutRate > 0.0, "solved L4 plate has positive outflow rate");
        planet::Planet pRun = p;
        const double dtMod = 18.0 / solvedOutRate; // outflowFrac ~ 12-18 -> > 16 substeps (old cap)
        const auto st = tectonics::stepTectonics(planet::planetTectonicsContext(pRun), dtMod, {}, nullptr);
        if (!(st.ok && st.crustSubsteps > 16 && st.crustSubsteps <= 128 && st.maxOutflowCfl <= 0.5 + 1.0e-12)) {
            std::cerr << "  [CFL debug] ok=" << st.ok << " rheoConv=" << st.rheologyConverged
                      << " cflExh=" << st.cflExhausted << " substeps=" << st.crustSubsteps
                      << " maxCfl=" << st.maxOutflowCfl << " dtMod=" << dtMod << "\n";
        }
        require(st.ok && st.crustSubsteps > 16 && st.crustSubsteps <= 128 && st.maxOutflowCfl <= 0.5 + 1.0e-12,
                "crust transport lifts substep count past old 16 cap while maintaining outflow CFL <= 0.5");

        planet::Planet pExt = p;
        for (double& v : pExt.mantle.velEast) v *= 12.0;
        for (double& v : pExt.mantle.velNorth) v *= 12.0;
        const auto stExt = tectonics::stepTectonics(planet::planetTectonicsContext(pExt), dtMod, {}, nullptr);
        require(!stExt.ok && stExt.cflExhausted,
                "extreme crust outflow aborts cleanly with cflExhausted=true (zero silent CFL cap)");
    }

    std::cout << "  [2] Zero silent CFL cap in crust transport PASS\n";
}

void testBinghamSmoothKneeAndL6ThinSheetValidity() {
    // (a) Smooth C^infty p=8 Bingham knee: strictly positive, monotone non-increasing, no derivative jump.
    const auto prof = rheology::prepareLidStrengthProfile(288.0, 90'000.0, 0.60, 0.0, 0.0, 1580.0, 0.0, 0.0, 1.0, 0.0);
    double prevVisc = std::numeric_limits<double>::infinity();
    for (int k = -18; k <= -11; ++k) {
        const double rate = std::pow(10.0, double(k));
        const double v = rheology::lidViscosityForStrain(prof, rate, 0.5, 1.0);
        require(std::isfinite(v) && v > 0.0 && v <= prevVisc * (1.0 + 1.0e-12),
                "Bingham yield-knee regularized viscosity is positive, finite, and monotone");
        prevVisc = v;
    }

    // (b) 2D thin-sheet validity audit at L6 (~111 km, 40,962 cells) with a deep 200 km cratonic root
    //     plus strict 1-vs-4 worker bit-exactness.
    planet::Planet p1 = planet::evolvePlanet(77, 0.0, grid::PlanetaryGridSpec::fromLevels(6, 6, 7));
    const auto& g = *p1.grid;
    const size_t n = size_t(g.cells);
    require(n == 40962, "L6 tectonic grid has 40,962 cells (~111 km spacing)");
    p1.state.magmaOceanClosed = true;
    p1.state.mantlePotentialKelvin = 1600.0;
    p1.climate.surfaceKelvin = 288.0;
    p1.state.surfaceThermalResponse = 0.0;
    p1.crust.magmaShare.assign(n, 0.0f);
    p1.tectonics.damage.assign(n, 0.0f);

    const geometry::Vec3 cratonAxis{0.0, 0.0, 1.0};
    std::vector<int> cratonInterior;
    for (size_t i = 0; i < n; ++i) {
        const double cosAng = dot(g.centre[i], cratonAxis);
        const bool inCraton = cosAng > 0.90; // ~26 deg cap (~2900 km cratonic shield)
        const bool deepInterior = cosAng > 0.95;
        const bool mobileMargin = !inCraton && cosAng > 0.80;
        p1.lid.solidLid[i] = inCraton ? 200'000.0f : 70'000.0f;
        p1.crust.cratonKeel[i] = inCraton ? 0.85f : 0.0f;
        p1.crust.felsic[i] = (inCraton ? 40'000.0 : 0.0) * g.area[i];
        p1.crust.basalt[i] = (inCraton ? 0.0 : 7'000.0) * g.area[i];
        if (mobileMargin) p1.tectonics.damage[i] = 0.85f;
        if (deepInterior) cratonInterior.push_back(int(i));
    }
    // Drive realistic 5 cm/yr tectonic mantle flow across the craton-ocean margin.
    for (size_t k = 0; k < p1.mantle.velEast.size(); ++k) {
        p1.mantle.velEast[k] = 0.05;
        p1.mantle.velNorth[k] = 0.03 * ((k & 1u) ? 1.0 : -1.0);
    }
    p1.state.lithosphereM = 90'000.0;
    planet::Planet p4 = p1;

    tectonics::TectonicsScratch sc1, sc4;
    tectonics::solvePlateRheology(planet::planetTectonicsContext(p1), 1.0e6, {}, nullptr, sc1);
    core::Workers pool(3);
    tectonics::solvePlateRheology(planet::planetTectonicsContext(p4), 1.0e6, {}, &pool, sc4);

    require(p1.tectonics.lastSolveConverged && p1.tectonics.lastForceError <= 1.0,
            "L6 deep cratonic root thin-sheet rheology converges cleanly (forceErr <= 1.0)");
    require(p1.tectonics.lastForceError == p4.tectonics.lastForceError
            && p1.lid.velocity == p4.lid.velocity
            && p1.lid.strainRate == p4.lid.strainRate
            && p1.tectonics.damage == p4.tectonics.damage,
            "L6 thin-sheet rheology is bit-exact between 1 and 4 worker threads");

    // Verify no unphysical sub-sheet short-wavelength deformation (k*H > 1) inside deep 200 km cratonic root:
    // Rigid rotation around a cap-interior Euler pole has zero strain rate even where v reverses across the pole;
    // true short-wavelength instability would spike interior strain rate or 1-cell strain roughness.
    double cratonRmsStrain = 0.0, cratonMaxStrain = 0.0, oceanRmsStrain = 0.0, cratonRoughSum = 0.0;
    size_t oceanCount = 0;
    for (int ci : cratonInterior) {
        const double sr = double(p1.lid.strainRate[size_t(ci)]);
        cratonRmsStrain += sr * sr;
        cratonMaxStrain = std::max(cratonMaxStrain, sr);
        double nbMean = 0.0;
        int nbCnt = 0;
        for (uint8_t k = 0; k < g.degree[size_t(ci)]; ++k) {
            const int nb = g.neighbors[size_t(ci)][k];
            if (dot(g.centre[size_t(nb)], cratonAxis) <= 0.95) continue;
            nbMean += double(p1.lid.strainRate[size_t(nb)]);
            ++nbCnt;
        }
        if (nbCnt > 0) {
            const double diff = sr - nbMean / double(nbCnt);
            cratonRoughSum += diff * diff;
        }
    }
    for (size_t i = 0; i < n; ++i) {
        if (p1.crust.cratonKeel[i] == 0.0f) {
            const double sr = double(p1.lid.strainRate[i]);
            oceanRmsStrain += sr * sr;
            ++oceanCount;
        }
    }
    cratonRmsStrain = std::sqrt(cratonRmsStrain / double(std::max<size_t>(1, cratonInterior.size())));
    const double cratonRoughRms = std::sqrt(cratonRoughSum / double(std::max<size_t>(1, cratonInterior.size())));
    oceanRmsStrain = std::sqrt(oceanRmsStrain / double(std::max<size_t>(1, oceanCount)));
    const double strainRatio = cratonRmsStrain / std::max(1.0e-30, oceanRmsStrain);
    const double roughRatio = cratonRoughRms / std::max(1.0e-30, oceanRmsStrain);
    require(strainRatio < 0.25 && roughRatio < 0.05,
            "L6 deep 200 km cratonic root remains coherent without sub-sheet short-wavelength instability");

    std::cout << "  [3] Bingham smooth knee, L6 cratonic thin-sheet validity (craton/ocean strain="
              << strainRatio << ", rough=" << roughRatio << ", forceErr=" << p1.tectonics.lastForceError
              << ") & 1v4 bit-exact PASS\n";
}

void testMetricStencilsShadowAnd40kmImpact() {
    // (a) Pure SI SubductionShadow across L5 (~223 km) & L6 (~111 km):
    //     Verify a thin plate (Te ~ 12 km, pi*alpha ~ 115 km) does NOT shadow a >200 km cell on L5 or L6,
    //     while a mature 85 km plate (pi*alpha ~ 295 km) DOES shadow trailing cells strictly inside pi*alpha.
    for (int level : {5, 6}) {
        auto checkAtLid = [&](double lidM, double minChordM, double maxChordM) -> bool {
            planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
            const auto& g = *p.grid;
            const size_t n = size_t(g.cells);
            p.state.magmaOceanClosed = true;
            p.state.mantlePotentialKelvin = 1580.0;
            p.climate.surfaceKelvin = 288.0;
            p.state.surfaceThermalResponse = 0.0;
            p.state.lithosphereM = lidM;
            p.lid.solidLid.assign(n, float(lidM));
            p.lid.velocity.assign(n, geometry::Vec3{});
            p.crust.magmaShare.assign(n, 0.0f);
            p.crust.felsic.assign(n, 0.0);
            p.crust.basalt.assign(n, 0.0);
            for (size_t i = 0; i < n; ++i) p.crust.basalt[i] = 6'000.0 * g.area[i];
            int donor = 20;
            int over = g.neighbors[size_t(donor)][0];
            int e0 = g.cellEdges[size_t(donor)][0];
            const geometry::Vec3 dir0 = normalized(g.centre[size_t(over)] - g.centre[size_t(donor)]);
            int target = -1;
            for (int c = 0; c < g.cells; ++c) {
                if (c == donor || c == over) continue;
                const geometry::Vec3 step = g.centre[size_t(c)] - g.centre[size_t(donor)];
                const double chordM = length(step) * geometry::PlanetRadius;
                if (dot(step, dir0) < -0.5 * length(step) && chordM >= minChordM && chordM <= maxChordM) {
                    target = c;
                    break;
                }
            }
            require(target >= 0, "found trailing test cell at requested SI chord distance");
            int targetEdge = -1;
            for (uint8_t k = 0; k < g.degree[size_t(target)]; ++k) {
                const int nb = g.neighbors[size_t(target)][k];
                if (nb != donor && nb != over) { targetEdge = g.cellEdges[size_t(target)][k]; break; }
            }
            p.lid.solidLid[size_t(target)] = float(std::max(lidM, 42'000.0));
            p.tectonics.damage.assign(n, 0.8f);
            p.tectonics.underthrust.clear();
            tectonics::SlabPathContact existing{};
            existing.donor = donor;
            existing.edge = e0;
            existing.path.signedAttachedKg = 1.0e20;
            tectonics::SlabPathParcel parcel{};
            parcel.farM = 250'000.0;
            parcel.intake.material.basalt = 1.0e12;
            existing.path.pending.push_back(parcel);
            p.tectonics.underthrust.push_back(existing);
            const auto& te = g.edges[size_t(targetEdge)];
            const geometry::Vec3 towardOver = te.normal * (te.left == target ? 1.0 : -1.0);
            p.lid.velocity[size_t(target)] = towardOver * 0.05;
            std::vector<double> comp(g.edges.size(), 0.0), locClose(g.edges.size(), 0.0);
            comp[size_t(targetEdge)] = 5.0e12;
            locClose[size_t(targetEdge)] = 0.05;
            tectonics::subductCrust(planet::planetSubductionContext(p), 1.0e6, nullptr, comp, {}, {}, locClose);
            for (const auto& c : p.tectonics.underthrust)
                if (c.edge == targetEdge) return true; // nucleated (NOT shadowed)
            return false; // shadowed
        };
        // Mature 85 km plate (pi*alpha ~ 295 km): shadows a trailing cell at 180..255 km on both L5 & L6.
        require(!checkAtLid(85'000.0, 180'000.0, 255'000.0),
                "mature 85 km plate shadows in-range trailing cell across L5 & L6");
        // Thin 25 km plate (pi*alpha ~ 115 km): does NOT shadow a trailing cell at 180..255 km on L5 or L6.
        require(checkAtLid(25'000.0, 180'000.0, 255'000.0),
                "thin 25 km plate does not artificially shadow out-of-range trailing cell across L5 & L6");
    }

    // (b) 40 km ImpactExcavation centre-vs-edge excavation & ejecta conservation across L4/L5/L6:
    double refExcavatedM3 = -1.0;
    for (int level : {4, 5, 6}) {
        planet::Planet tpl = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
        const auto& g = *tpl.grid;
        const size_t n = size_t(g.cells);
        tpl.state.magmaOceanClosed = true;
        tpl.crust.magmaShare.assign(n, 0.0f);
        tpl.crust.felsic.assign(n, 0.0);
        tpl.crust.basalt.assign(n, 0.0);
        tpl.crust.sediment.assign(n, 0.0);
        tpl.crust.basaltSediment.assign(n, 0.0);
        for (size_t i = 0; i < n; ++i) tpl.crust.felsic[i] = 35'000.0 * g.area[i];
        double totalFelsicBefore = 0.0;
        for (double v : tpl.crust.felsic) totalFelsicBefore += v;

        const geometry::Vec3 cellCentre = g.centre[20];
        const auto& tri = g.triangles[0];
        const geometry::Vec3 cellEdge = normalized(g.centre[size_t(tri.v[0])] + g.centre[size_t(tri.v[1])] + g.centre[size_t(tri.v[2])]);

        for (geometry::Vec3 dir : {cellCentre, cellEdge}) {
            planet::Planet p = tpl;
            impacts::ImpactCrater c{};
            c.id = 40'000ULL + uint64_t(level);
            c.unitDir = dir;
            c.formedAtYears = 1.0e6;
            c.radiusM = 40'000.0;
            c.depthM = 2'500.0;
            c.rimHeightM = 600.0;
            c.ejectaRadiusM = 104'000.0;
            c.cosReach = std::cos(c.ejectaRadiusM / geometry::PlanetRadius);
            c.freshness = 1.0;
            p.impacts.craters = {c};

            auto ictx = planet::planetImpactContext(p);
            const bool didExc = impacts::applyCratersToPlanet(ictx);
            require(didExc && p.impacts.craters[0].excavatedOnGrid,
                    "40 km crater excavates consistently at both cell centre and edge across L4/L5/L6");
            double excavatedM3 = 0.0, depositedSedM3 = 0.0, felsicAfter = 0.0;
            bool cavityCollarDisjoint = true;
            for (size_t i = 0; i < n; ++i) {
                const double cutF = std::max(0.0, tpl.crust.felsic[i] - p.crust.felsic[i]);
                if (cutF > 0.0 && p.crust.sediment[i] > 0.0) cavityCollarDisjoint = false;
                excavatedM3 += cutF;
                depositedSedM3 += p.crust.sediment[i];
                felsicAfter += p.crust.felsic[i] + p.crust.sediment[i];
            }
            require(cavityCollarDisjoint, "40 km crater ejecta collar is strictly disjoint from excavated cavity cells");
            require(excavatedM3 > 1.0e12, "40 km crater excavates physical rock volume");
            require(std::abs(depositedSedM3 - excavatedM3) / excavatedM3 < 1.0e-12
                    && std::abs(felsicAfter - totalFelsicBefore) / totalFelsicBefore < 1.0e-13,
                    "40 km crater conserves excavated rock into ejecta collar to machine precision");
            if (refExcavatedM3 < 0.0) refExcavatedM3 = excavatedM3;
            require(std::abs(excavatedM3 - refExcavatedM3) / refExcavatedM3 < 1.0e-12,
                    "40 km crater excavated volume is identical at centre vs edge and across L4/L5/L6");
        }
    }

    std::cout << "  [4] Pure SI SubductionShadow (L5/L6) & 40 km ImpactExcavation centre-vs-edge conservation (L4/L5/L6, V="
              << refExcavatedM3 / 1.0e9 << " km^3) PASS\n";
}

void testL6HadeanAndersonRegimeConvergence() {
    // (a) Exact 3D incompressible thin-sheet Anderson (1951) regime boundary at div/eps_II = +-1/sqrt(3):
    //     uniaxial tension (+1/sqrt(3)) and plane-strain extension (+1.0) both have sigma_1 = sigma_v
    //     (pure normal faulting, extShare = 1.0, zero spurious softening slope between +1/sqrt(3) and +1.0).
    const double invSqrt3 = 1.0 / std::sqrt(3.0);
    require(rheology::andersonExtensionShare(0.0, 0.0) == 0.5,
            "andersonExtensionShare defaults to strike-slip (0.5) at zero strain");
    require(std::abs(rheology::andersonExtensionShare(0.0, 1.0) - 0.5) < 1.0e-12,
            "andersonExtensionShare maps pure strike-slip (div=0) to 0.5");
    require(rheology::andersonExtensionShare(invSqrt3, 1.0) == 1.0
            && rheology::andersonExtensionShare(1.0, 1.0) == 1.0,
            "andersonExtensionShare saturates at 1.0 from uniaxial tension (+1/sqrt(3)) through plane-strain extension");
    require(rheology::andersonExtensionShare(-invSqrt3, 1.0) == 0.0
            && rheology::andersonExtensionShare(-1.0, 1.0) == 0.0,
            "andersonExtensionShare saturates at 0.0 from uniaxial compression (-1/sqrt(3)) through plane-strain thrust");
    const auto hProf = rheology::prepareLidStrengthProfile(385.0, 35'000.0, 0.41, 0.0, 0.0, 1788.0, 0.0, 0.0, 1.0, 0.0);
    const double viscUniax = rheology::lidViscosityForStrain(hProf, 1.0e-16, rheology::andersonExtensionShare(invSqrt3, 1.0), 1.0);
    const double viscPlane = rheology::lidViscosityForStrain(hProf, 1.0e-16, rheology::andersonExtensionShare(1.0, 1.0), 1.0);
    require(viscUniax == viscPlane && viscUniax > 0.0,
            "pure normal-faulting regime has zero spurious strain-softening cliff between div/sr=1/sqrt(3) and 1.0");

    // (b) L6 (~111 km, 40,962 cells) intact Hadean oceanic lithosphere (~35 km, Tp=1788 K, Ts=385 K,
    //     dmg=0, inherited fabric aniso=0.35) under a ~500 km wide divergent mantle upwelling belt (~30 cm/yr):
    //     must converge cleanly across consecutive steps (both 500 kyr and 8 kyr) and remain 1-vs-4 bit-exact.
    planet::Planet p1 = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(6, 6, 7));
    const auto& g = *p1.grid;
    const size_t n = size_t(g.cells);
    p1.state.magmaOceanClosed = true;
    p1.state.mantlePotentialKelvin = 1788.0;
    p1.climate.surfaceKelvin = 385.0;
    p1.state.surfaceThermalResponse = 0.0;
    p1.state.lithosphereM = 35'000.0;
    p1.ocean.surfaceWater = 1.2e18;
    p1.ocean.seaLevel = 0.0;
    p1.ocean.oceanWet.assign(n, 1);
    p1.ocean.marineCellM3.assign(n, 2500.0 * g.area[0]);
    p1.topography.elevation.assign(n, -2500.0f);
    p1.crust.magmaShare.assign(n, 0.0f);
    p1.crust.felsic.assign(n, 0.0);
    p1.tectonics.damage.assign(n, 0.0f);
    for (size_t i = 0; i < n; ++i) {
        const double z = g.centre[i].z;
        p1.lid.solidLid[i] = float(34'000.0 + 3'000.0 * std::abs(z));
        p1.crust.basalt[i] = 15'000.0 * g.area[i];
        p1.tectonics.fabric.cells[i].principalAxis = normalized(geometry::Vec3{-g.centre[i].y, g.centre[i].x, 0.0});
        p1.tectonics.fabric.cells[i].anisotropy = 0.35f;
    }
    const auto& mb = p1.mantle.spectralBasis();
    for (int j = 0; j < mb.nLat; ++j) {
        const double mu = mb.mu[size_t(j)];
        const double divDrive = std::tanh(mu / 0.08); // ~500 km wide equatorial extensional belt (~5 L6 cells)
        for (int i = 0; i < mb.nLon; ++i) {
            const size_t idx = size_t(j * mb.nLon + i);
            p1.mantle.temp[idx] = 0.0;
            p1.mantle.velEast[idx] = 0.05 * mb.cosLat[size_t(j)];
            p1.mantle.velNorth[idx] = 0.30 * divDrive;
        }
    }
    planet::Planet p4 = p1;
    core::Workers pool(3);
    tectonics::TectonicsScratch sc1, sc4;
    double maxErr = 0.0;
    for (double dt : {500'000.0, 500'000.0, 8'000.0}) {
        tectonics::solvePlateRheology(planet::planetTectonicsContext(p1), dt, {}, nullptr, sc1);
        tectonics::solvePlateRheology(planet::planetTectonicsContext(p4), dt, {}, &pool, sc4);
        require(p1.tectonics.lastSolveConverged && p1.tectonics.lastForceError <= 1.0,
                "L6 Hadean intact extensional belt converges strictly without limit-cycle halt");
        require(p1.tectonics.lastForceError == p4.tectonics.lastForceError
                && p1.lid.velocity == p4.lid.velocity
                && p1.lid.strainRate == p4.lid.strainRate
                && p1.tectonics.damage == p4.tectonics.damage,
                "L6 Hadean intact extensional belt is bit-exact between 1 and 4 worker threads");
        maxErr = std::max(maxErr, p1.tectonics.lastForceError);
    }

    std::cout << "  [5] Exact Anderson (1951) +-1/sqrt(3) thin-sheet boundary & L6 Hadean extensional convergence (maxForceErr="
              << maxErr << ", 1v4 bit-exact) PASS\n";
}

void testAuditSurgicalP2Contracts() {
    // (a) FlexuralSolver: zero RHS with non-zero zero-mean warm start -> u == 0; mismatched sizes -> converged=false;
    //     Cholesky buffers pre-allocated before runTeam (zero reallocation inside worker team).
    {
        const auto g = grid::cachedIcoGrid(4);
        const size_t n = size_t(g->cells);
        isostasy::FlexWorkspace ws;
        std::vector<double> sol(n, 0.0), rhs(n, 0.0), kNorm(n, 1.0), rig(n, 1.0e14);

        // Mismatched sizes -> converged == false.
        std::vector<double> shortRhs(n - 1, 0.0);
        const auto badRhs = isostasy::solveFlexuralPlate(*g, ws, sol, shortRhs, kNorm, rig, {}, false, nullptr);
        require(!badRhs.converged && !std::isfinite(badRhs.relativeResidual),
                "FlexuralSolver returns converged=false on mismatched RHS size");
        std::vector<double> shortSol(n - 1, 0.0);
        const auto badSol = isostasy::solveFlexuralPlate(*g, ws, shortSol, rhs, kNorm, rig, {}, false, nullptr);
        require(!badSol.converged && !std::isfinite(badSol.relativeResidual),
                "FlexuralSolver returns converged=false on mismatched solution size");

        // Zero RHS with non-zero K-weighted-zero-mean warm start (1 vs 4 workers).
        double wPos = 0.0, wNeg = 0.0;
        for (size_t i = 0; i < n; ++i) (g->centre[i].z >= 0.0 ? wPos : wNeg) += g->area[i];
        for (size_t i = 0; i < n; ++i) sol[i] = g->centre[i].z >= 0.0 ? (100.0 / wPos) * wNeg : -100.0;
        std::vector<double> sol4 = sol;
        core::Workers pool(3);
        const auto st1 = isostasy::solveFlexuralPlate(*g, ws, sol, rhs, kNorm, rig, {}, false, nullptr);
        const auto st4 = isostasy::solveFlexuralPlate(*g, ws, sol4, rhs, kNorm, rig, {}, false, &pool);
        double maxAbs1 = 0.0, maxAbs4 = 0.0;
        for (size_t i = 0; i < n; ++i) {
            maxAbs1 = std::max(maxAbs1, std::abs(sol[i]));
            maxAbs4 = std::max(maxAbs4, std::abs(sol4[i]));
        }
        require(st1.converged && st4.converged && maxAbs1 == 0.0 && maxAbs4 == 0.0,
                "FlexuralSolver zeroes non-zero zero-mean warm start cleanly on zero RHS (1v4 bit-exact)");

        // Cholesky buffer pre-allocation before runTeam.
        isostasy::FlexWorkspace wsChol;
        auto mg = isostasy::ensureFlexMultigrid(*g, wsChol.mg);
        require(mg != nullptr, "ensureFlexMultigrid builds hierarchy for L4");
        const auto& coarsest = mg->levels.back();
        const size_t nc = size_t(coarsest.grid->cells);
        require(coarsest.cholL.size() == nc * nc && coarsest.cholInvDiag.size() == nc,
                "ensureFlexMultigrid pre-allocates Cholesky buffers before runTeam");
        const double* preL = coarsest.cholL.data();
        const double* preD = coarsest.cholInvDiag.data();
        for (size_t i = 0; i < n; ++i) rhs[i] = 500.0 * g->centre[i].z;
        sol.assign(n, 0.0);
        const auto stSolve = isostasy::solveFlexuralPlate(*g, wsChol, sol, rhs, kNorm, rig, {}, false, &pool);
        require(stSolve.converged && coarsest.cholL.data() == preL && coarsest.cholInvDiag.data() == preD && coarsest.choleskyReady,
                "FlexuralSolver factorizes coarsest Cholesky in-place inside runTeam with zero reallocation");
    }

    // (b) DuctileCreepSolver: Perzyna background term consistent in simplified-branch check (zero jump at 1.25e-12 s^-1).
    {
        constexpr double EtaDiff = 1.0e18;
        constexpr double Yield = 1.0e6;
        constexpr double Cap = 1.0e25;
        constexpr double Inactive = 1.0e30;
        const auto evalStress = [&](double rate, double etaDiff) {
            const double eta = rheology::solveCappedDuctileViscosity(
                rate, 0.5 / rate, Cap, Yield, etaDiff, Inactive, Inactive, 0.0, 0.0);
            return 2.0 * eta * rate;
        };
        const double r0 = 1.25e-12;
        const double sLo = evalStress(r0 * (1.0 - 1.0e-9), EtaDiff);
        const double sMid = evalStress(r0, EtaDiff);
        const double sHi = evalStress(r0 * (1.0 + 1.0e-9), EtaDiff);
        require(std::abs(sMid - 2.5e6) / 2.5e6 < 1.0e-3 &&
                std::abs(sHi - sLo) / sMid < 1.0e-7,
                "DuctileCreepSolver has zero 2.5->26 MPa discontinuity at 1.25e-12 s^-1 (Perzyna included)");

        // Also check continuity right across the exact 8*sigmaLimit fast-path boundary
        // (matching smoothMinP8's r <= 0.125 exact cutoff: r^8 / 8 = 7.45e-9 < 1e-8).
        constexpr double PerzynaBgEta = 1.0e19;
        const double sigmaYield = Yield + 2.0 * PerzynaBgEta * r0;
        const double etaBoundary = (8.0 * sigmaYield) / (2.0 * r0);
        const double bLo = evalStress(r0, etaBoundary * (1.0 - 1.0e-9));
        const double bHi = evalStress(r0, etaBoundary * (1.0 + 1.0e-9));
        require(std::abs(bHi - bLo) / std::max(1.0, bHi) < 1.0e-8,
                "DuctileCreepSolver is continuous to < 1e-8 across the 8*sigmaLimit fast-path boundary");
    }

    // (c) RheologyPicard: converged nextLen refreshes triangle weights & Reuss ratios (zero stale shear discrepancy).
    {
        planet::Planet p = planet::evolvePlanet(42, 15.0e6, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
        tectonics::TectonicsScratch sc;
        tectonics::solvePlateRheology(planet::planetTectonicsContext(p), 1.0e6, {}, nullptr, sc);
        require(p.tectonics.lastSolveConverged, "L4 Picard rheology converges cleanly for Reuss shear audit");

        // Recompute exact Reuss shear directly from committed (lengthSquared, velocity) with reuseCachedState=false.
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        require(sc.rheology != nullptr, "TectonicsScratch retains RheologyWorkspace");
        const auto& rws = *sc.rheology;
        require(rws.lidWs && rws.lengthSquared.size() == n, "rheology workspace holds final committed lengthSquared");
        rheology::LidMomentumWorkspace freshWs = *rws.lidWs;
        std::vector<rheology::LidStrain> freshRates = rws.rates;
        for (auto& r : freshRates) r.shear = 0.0;
        rheology::recoverLidShearRates(g, *p.tectonics.lidGeometry, freshWs.forcing, freshWs,
                                       rws.lengthSquared, freshRates, false, nullptr);
        double maxRelDiff = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double scale = std::max({1.0e-20, std::abs(rws.rates[i].shear), std::abs(freshRates[i].shear)});
            maxRelDiff = std::max(maxRelDiff, std::abs(rws.rates[i].shear - freshRates[i].shear) / scale);
        }
        require(maxRelDiff < 1.0e-12,
                "RheologyPicard refreshes triangle weights & Reuss ratios on accepted nextLen (zero stale shear discrepancy)");
    }

    std::cout << "  [6] Audit surgical P2s (FlexuralSolver zero-RHS/sizes/Cholesky, DuctileCreep Perzyna, Picard Reuss shear) PASS\n";
}

} // namespace

void testTransactionalAndMetricContracts() {
    testTransactionalRollbackAndPolicies();
    testCrustCflNoSilentCap();
    testBinghamSmoothKneeAndL6ThinSheetValidity();
    testMetricStencilsShadowAnd40kmImpact();
    testL6HadeanAndersonRegimeConvergence();
    testAuditSurgicalP2Contracts();
    std::cout << "  [MR-4] Transactional staging, CFL fix, Bingham stabilization, L6 thin-sheet & metric stencils PASS\n";
}
