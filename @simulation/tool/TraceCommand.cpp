#include "Arguments.hpp"
#include "ForensicCheckpoint.hpp"
#include "TraceFormat.hpp"
#include "TraceObserver.hpp"

#include "planet/fn/GeologyPipeline.hpp"
#include "planet/fn/PlanetInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace derivean;
using namespace derivean::forensic;

namespace {

struct StepVelRecord {
    double dtYears{};
    std::vector<geometry::Vec3> velocity;
};

geometry::Vec3 advectOnSphere(const grid::IcoGrid& g, const std::vector<geometry::Vec3>& vel,
                              geometry::Vec3 u, double dtYears, double sign) noexcept {
    if (vel.size() != size_t(g.cells)) return u;
    const auto tri = grid::locateTriangleUnit(g, u);
    const geometry::Vec3 v = vel[size_t(tri.v[0])] * tri.w[0]
                           + vel[size_t(tri.v[1])] * tri.w[1]
                           + vel[size_t(tri.v[2])] * tri.w[2];
    const geometry::Vec3 tang = v - u * geometry::dot(v, u);
    return geometry::normalized(u + tang * ((sign * dtYears) / geometry::PlanetRadius));
}

} // namespace

int traceCommand(const Arguments& args) {
    double latDeg = 0.0, lonDeg = 0.0;
    if (!parseLatLon(args, latDeg, lonDeg)) {
        std::fprintf(stderr, "usage: terra trace --at <lat,lon> [--seed N] [--from Y0] [--to Y1 | --window W | --steps N] [--checkpoint FILE] [--disable=a,b] [--allow-stale-physics] [--json]\n");
        return 2;
    }

    planet::GeologyPipelineConfig cfg;
    cfg.disabledProcesses = parseCsvList(args.text("disable", ""));
    const auto pipeline = planet::compileGeologyPipeline(cfg);
    if (!pipeline.valid) {
        std::fprintf(stderr, "trace pipeline error: %s\n", pipeline.error.c_str());
        return 1;
    }
    const auto disabledNodes = pipeline.disabledNodeIds();

    double workersNum = 4.0, windowYears = 50.0e6, parsedFrom = 0.0, parsedTo = 4.6e9, stepsNum = 0.0;
    std::string err;
    if (!parseOptionalDouble(args, "workers", 4.0, workersNum, err)
        || !parseOptionalDouble(args, "window", 50.0e6, windowYears, err)
        || !parseOptionalDouble(args, "from", 0.0, parsedFrom, err)
        || !parseOptionalDouble(args, args.has("to") ? "to" : "age", 4.6e9, parsedTo, err)
        || !parseOptionalDouble(args, "steps", 0.0, stepsNum, err)) {
        std::fprintf(stderr, "trace error: %s\n", err.c_str());
        return 2;
    }
    const bool hasFrom = args.has("from");
    const bool hasTo = args.has("to") || args.has("age");
    const bool hasSteps = args.has("steps");
    if (workersNum < 1.0 || windowYears <= 0.0 || (hasFrom && parsedFrom < 0.0) || (hasTo && parsedTo < 0.0)
        || (hasFrom && hasTo && parsedFrom > parsedTo) || (hasSteps && stepsNum < 1.0)) {
        std::fprintf(stderr, "trace error: invalid time window or step bounds\n");
        return 2;
    }
    const int workerCount = std::max(1, int(workersNum));
    core::Workers workers(workerCount);
    const double targetTo = parsedTo;
    const double targetFrom = hasFrom ? parsedFrom
        : (args.has("checkpoint") ? -1.0 : std::max(0.0, targetTo - windowYears));

    auto loaded = resolvePlanetForForensics(args, targetFrom >= 0.0 ? targetFrom : 1e20, &workers, err);
    if (!loaded) {
        std::fprintf(stderr, "trace error: %s\n", err.c_str());
        return 1;
    }
    planet::Planet& planet = loaded->planet;
    if (hasFrom && planet.time > targetFrom + 1.0) {
        std::fprintf(stderr, "trace error: checkpoint age %.6g yr exceeds requested --from %.6g yr\n", planet.time, targetFrom);
        return 1;
    }
    if (hasTo && planet.time > targetTo + 1.0) {
        std::fprintf(stderr, "trace error: checkpoint age %.6g yr exceeds requested --to %.6g yr\n", planet.time, targetTo);
        return 1;
    }
    bool completed = true;
    std::string haltReason;
    int retries = 0, totalCrustSubsteps = 0, maxCrustSubsteps = 0;
    double maxRheoErr = 0.0, maxFlexRes = 0.0, maxHydroDeltaM = 0.0;
    if (targetFrom > 0.0 && planet.time + 1.0 < targetFrom) {
        planet::advanceGeology(planet, targetFrom, &workers);
        const auto& st = planet.lastGeologyStatus;
        if (!st.committed && st.reason != planet::GeologyFailureReason::None) {
            completed = false;
            haltReason = std::string("seek to --from failed: ") + planet::geologyFailureReasonLabel(st.reason);
            retries += st.retriesUsed;
            totalCrustSubsteps += st.lastCrustSubsteps;
            maxCrustSubsteps = std::max(maxCrustSubsteps, st.lastCrustSubsteps);
            maxRheoErr = std::max(maxRheoErr, st.lastRheologyForceError);
            maxFlexRes = std::max(maxFlexRes, st.lastFlexureResidual);
            maxHydroDeltaM = std::max(maxHydroDeltaM, st.lastHydroCoupledDeltaM);
            std::fprintf(stderr, "trace halted before window at t=%.4f Gyr (%s; flexRes=%.3g hydroDelta=%.3g m)\n",
                         planet.time * 1e-9, haltReason.c_str(), st.lastFlexureResidual, st.lastHydroCoupledDeltaM);
        }
    }

    const double startAge = planet.time;
    const int explicitSteps = hasSteps ? int(stepsNum) : 0;
    const double requestedFromAge = hasFrom ? parsedFrom : startAge;
    const double endAge = hasTo ? targetTo : (startAge + windowYears);
    const geometry::Vec3 targetU = latLonToUnit(latDeg, lonDeg);
    const bool backtraceEnd = completed && !args.has("at-start") && !args.has("no-backtrace");

    geometry::Vec3 lagU = targetU;
    std::vector<geometry::Vec3> lagTrajectory;
    if (backtraceEnd) {
        planet::Planet scout = planet;
        std::vector<StepVelRecord> velHistory;
        int scoutSteps = 0;
        while (true) {
            const double dt = explicitSteps > 0
                ? (scoutSteps < explicitSteps ? planet::ensureNextGeologyStepYears(scout, scout.time + 1.0e8, &workers) : 0.0)
                : planet::ensureNextGeologyStepYears(scout, endAge, &workers);
            if (dt <= 0.0 || (explicitSteps == 0 && scout.time + dt > endAge)) break;
            const auto st = planet::stepSingleGeologyWithPipeline(scout, dt, pipeline, nullptr, &workers);
            if (!st.committed) break;
            velHistory.push_back({st.committedDtYears, scout.lid.velocity});
            ++scoutSteps;
        }
        lagTrajectory.resize(velHistory.size() + 1);
        geometry::Vec3 cur = targetU;
        lagTrajectory[velHistory.size()] = cur;
        for (size_t k = velHistory.size(); k-- > 0;) {
            cur = advectOnSphere(*planet.grid, velHistory[k].velocity, cur, velHistory[k].dtYears, -1.0);
            lagTrajectory[k] = cur;
        }
        lagU = lagTrajectory.empty() ? targetU : lagTrajectory.front();
    }

    TraceObserver obs;
    obs.eulerU = targetU;
    obs.lagU = lagU;
    obs.eulerCell = grid::locateCellUnit(*planet.grid, targetU);
    obs.lagCell = grid::locateCellUnit(*planet.grid, lagU);
    const auto eulStart = sampleCellForensic(planet, obs.eulerCell, obs.eulerU);
    const auto lagStart = sampleCellForensic(planet, obs.lagCell, obs.lagU);
    double lagStartLat = 0.0, lagStartLon = 0.0;
    unitToLatLon(lagU, lagStartLat, lagStartLon);

    TransportDelta lagTransport{};
    std::vector<StepTimelineEntry> timeline;
    int committedSteps = 0;

    while (completed) {
        const double dt = explicitSteps > 0
            ? (committedSteps < explicitSteps ? planet::ensureNextGeologyStepYears(planet, planet.time + 1.0e8, &workers) : 0.0)
            : planet::ensureNextGeologyStepYears(planet, endAge, &workers);
        if (dt <= 0.0 || (explicitSteps == 0 && planet.time + dt > endAge)) break;

        const int prevLagCell = obs.lagCell;
        const geometry::Vec3 prevLagU = obs.lagU;
        const auto st = planet::stepSingleGeologyWithPipeline(planet, dt, pipeline, &obs, &workers);
        retries += st.retriesUsed;
        totalCrustSubsteps += st.lastCrustSubsteps;
        maxCrustSubsteps = std::max(maxCrustSubsteps, st.lastCrustSubsteps);
        maxRheoErr = std::max(maxRheoErr, st.lastRheologyForceError);
        maxFlexRes = std::max(maxFlexRes, st.lastFlexureResidual);
        maxHydroDeltaM = std::max(maxHydroDeltaM, st.lastHydroCoupledDeltaM);
        if (!st.committed) {
            completed = false;
            haltReason = planet::geologyFailureReasonLabel(st.reason);
            std::fprintf(stderr, "trace halted at t=%.4f Gyr (%s; flexRes=%.3g hydroDelta=%.3g m)\n",
                         planet.time * 1e-9, haltReason.c_str(), st.lastFlexureResidual, st.lastHydroCoupledDeltaM);
            break;
        }
        const auto stepCons = measureConservation(planet);
        if (stepCons.maxErr() >= obs.maxConsErr) {
            obs.maxConsErr = stepCons.maxErr();
            obs.worstStep = "step#" + std::to_string(committedSteps + 1);
        }
        ++committedSteps;

        // Advance Lagrangian parcel (per-step committed lid.velocity approximation) and record exact position/cell shift transport term.
        lagU = (size_t(committedSteps) < lagTrajectory.size())
            ? lagTrajectory[size_t(committedSteps)]
            : advectOnSphere(*planet.grid, planet.lid.velocity, lagU, st.committedDtYears, 1.0);
        const int nextLagCell = grid::locateCellUnit(*planet.grid, lagU);
        double stepTransportDElev = 0.0;
        if (nextLagCell != prevLagCell || geometry::length(lagU - prevLagU) > 1e-12) {
            const auto atOld = sampleCellForensic(planet, prevLagCell, prevLagU);
            const auto atNew = sampleCellForensic(planet, nextLagCell, lagU);
            lagTransport.add(atOld, atNew);
            stepTransportDElev = atNew.elevationM - atOld.elevationM;
        }
        obs.lagCell = nextLagCell;
        obs.lagU = lagU;
        double sLat = 0.0, sLon = 0.0;
        unitToLatLon(lagU, sLat, sLon);
        timeline.push_back({
            committedSteps, planet.time, st.committedDtYears, obs.eulerCell,
            obs.lastStepEulDElevM, obs.lastStepEulDLandformM, obs.lastStepEulDChannelM,
            nextLagCell, sLat, sLon, obs.lastStepLagLocalDElevM, stepTransportDElev,
            obs.lastStepTopStage, obs.lastStepTopStageDElevM, st.lastCrustSubsteps,
            st.lastRheologyForceError, st.lastFlexureResidual, stepCons.maxErr(),
            obs.lastStepStages,
        });
    }

    double lagEndLat = 0.0, lagEndLon = 0.0;
    unitToLatLon(lagU, lagEndLat, lagEndLon);
    double lagLocalDElev = 0.0, lagLocalDFelsic = 0.0, lagLocalDBasalt = 0.0, lagLocalDSed = 0.0, lagLocalDBasaltSed = 0.0;
    double lagLocalDDamage = 0.0, lagLocalDLF = 0.0, lagLocalDChan = 0.0;
    for (const std::string& id : obs.order) {
        const auto& a = obs.accum.at(id);
        if (!a.isSubStage) {
            lagLocalDElev += a.lagDElevM; lagLocalDFelsic += a.lagDFelsicKm;
            lagLocalDBasalt += a.lagDBasaltKm; lagLocalDSed += a.lagDSedKm; lagLocalDBasaltSed += a.lagDBasaltSedKm;
            lagLocalDDamage += a.lagDDamage; lagLocalDLF += a.lagDLandformM; lagLocalDChan += a.lagDChannelM;
        }
    }
    const TraceReport report{
        completed, haltReason, loaded->sourcePath, loaded->stalePhysicsLoaded, planet.seed, disabledNodes,
        requestedFromAge, startAge, endAge, planet.time, explicitSteps > 0 ? 0.0 : std::max(0.0, endAge - planet.time),
        explicitSteps, committedSteps, retries, obs.rolledBackAttempts, totalCrustSubsteps, maxCrustSubsteps,
        maxRheoErr, maxFlexRes, maxHydroDeltaM, latDeg, lonDeg, obs.eulerCell, eulStart, sampleCellForensic(planet, obs.eulerCell, obs.eulerU),
        lagStartLat, lagStartLon, lagEndLat, lagEndLon,
        std::acos(std::clamp(geometry::dot(latLonToUnit(lagStartLat, lagStartLon), lagU), -1.0, 1.0)) * geometry::PlanetRadius * 1e-3,
        lagStart, sampleCellForensic(planet, obs.lagCell, obs.lagU),
        lagLocalDElev, lagLocalDFelsic, lagLocalDBasalt, lagLocalDSed, lagLocalDBasaltSed,
        lagLocalDDamage, lagLocalDLF, lagLocalDChan, lagTransport, measureConservation(planet),
    };
    if (args.has("json")) printTraceJson(report, obs, timeline);
    else printTraceText(report, obs);
    return completed ? 0 : 1;
}
