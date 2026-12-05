#include "Arguments.hpp"
#include "ForensicCommon.hpp"

#include "planet/fn/GeologyPipeline.hpp"
#include "planet/fn/PlanetInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

using namespace derivean;
using namespace derivean::forensic;

namespace {

struct StageDeltaAccum {
    std::string id;
    std::string parent;
    bool isSubStage{false};
    int calls{0};
    uint64_t totalUs{0};
    double eulDElevM{};
    double eulDFelsicKm{};
    double eulDBasaltKm{};
    double eulDSedKm{};
    double eulDDamage{};
    double eulDLandformM{};
    double lagDElevM{};
    double lagDFelsicKm{};
    double lagDBasaltKm{};
    double lagDSedKm{};
    double lagDDamage{};
    double lagDLandformM{};
    double maxConsErr{};
};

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
    const double arc = (sign * dtYears) / geometry::PlanetRadius;
    return geometry::normalized(u + tang * arc);
}

struct TraceObserver final : planet::GeologyObserver {
    int eulerCell{-1};
    int lagCell{-1};
    std::vector<std::string> order;
    std::map<std::string, StageDeltaAccum> accum;
    std::vector<std::string> attemptOrder;
    std::map<std::string, StageDeltaAccum> attemptAccum;
    struct Pending {
        CellForensicSample eulBefore;
        CellForensicSample lagBefore;
    };
    std::vector<Pending> stack;
    int rolledBackAttempts{0};
    double maxConsErr{0.0};
    std::string worstStep;

    void onAttemptBegin(const planet::Planet&, double, int) noexcept override {
        stack.clear();
        attemptOrder.clear();
        attemptAccum.clear();
    }

    void beforeNode(const planet::Planet& planet, const planet::GeologyNodeEvent& ev) noexcept override {
        if (!ev.executed) return;
        const std::string key(ev.nodeId);
        if (attemptAccum.find(key) == attemptAccum.end()) {
            attemptOrder.push_back(key);
            StageDeltaAccum rec;
            rec.id = key;
            rec.parent = std::string(ev.parentId);
            rec.isSubStage = ev.isSubStage;
            attemptAccum.emplace(key, std::move(rec));
        }
        stack.push_back({sampleCellForensic(planet, eulerCell), sampleCellForensic(planet, lagCell)});
    }

    void afterNode(const planet::Planet& planet, const planet::GeologyNodeEvent& ev) noexcept override {
        if (!ev.executed || stack.empty()) return;
        const Pending prev = stack.back();
        stack.pop_back();
        const auto eulAfter = sampleCellForensic(planet, eulerCell);
        const auto lagAfter = sampleCellForensic(planet, lagCell);

        const std::string key(ev.nodeId);
        auto& a = attemptAccum.at(key);
        ++a.calls;
        a.totalUs += ev.elapsedUs;
        a.eulDElevM += (eulAfter.elevationM - prev.eulBefore.elevationM);
        a.eulDFelsicKm += (eulAfter.felsicKm - prev.eulBefore.felsicKm);
        a.eulDBasaltKm += (eulAfter.basaltKm - prev.eulBefore.basaltKm);
        a.eulDSedKm += (eulAfter.sedimentKm - prev.eulBefore.sedimentKm);
        a.eulDDamage += (eulAfter.damage - prev.eulBefore.damage);
        a.eulDLandformM += (eulAfter.landformReliefM - prev.eulBefore.landformReliefM);
        a.lagDElevM += (lagAfter.elevationM - prev.lagBefore.elevationM);
        a.lagDFelsicKm += (lagAfter.felsicKm - prev.lagBefore.felsicKm);
        a.lagDBasaltKm += (lagAfter.basaltKm - prev.lagBefore.basaltKm);
        a.lagDSedKm += (lagAfter.sedimentKm - prev.lagBefore.sedimentKm);
        a.lagDDamage += (lagAfter.damage - prev.lagBefore.damage);
        a.lagDLandformM += (lagAfter.landformReliefM - prev.lagBefore.landformReliefM);

        if (!ev.isSubStage) {
            const auto c = measureConservation(planet);
            a.maxConsErr = std::max(a.maxConsErr, c.maxErr());
        }
    }

    void onAttemptEnd(const planet::Planet&, bool committed) noexcept override {
        stack.clear();
        if (!committed) {
            ++rolledBackAttempts;
            attemptOrder.clear();
            attemptAccum.clear();
            return;
        }
        for (const std::string& key : attemptOrder) {
            const auto& src = attemptAccum.at(key);
            auto it = accum.find(key);
            if (it == accum.end()) {
                order.push_back(key);
                accum.emplace(key, src);
            } else {
                auto& dst = it->second;
                dst.calls += src.calls;
                dst.totalUs += src.totalUs;
                dst.eulDElevM += src.eulDElevM;
                dst.eulDFelsicKm += src.eulDFelsicKm;
                dst.eulDBasaltKm += src.eulDBasaltKm;
                dst.eulDSedKm += src.eulDSedKm;
                dst.eulDDamage += src.eulDDamage;
                dst.eulDLandformM += src.eulDLandformM;
                dst.lagDElevM += src.lagDElevM;
                dst.lagDFelsicKm += src.lagDFelsicKm;
                dst.lagDBasaltKm += src.lagDBasaltKm;
                dst.lagDSedKm += src.lagDSedKm;
                dst.lagDDamage += src.lagDDamage;
                dst.lagDLandformM += src.lagDLandformM;
                dst.maxConsErr = std::max(dst.maxConsErr, src.maxConsErr);
            }
        }
        attemptOrder.clear();
        attemptAccum.clear();
    }
};

} // namespace

int traceCommand(const Arguments& args) {
    double latDeg = 0.0, lonDeg = 0.0;
    if (!parseLatLon(args, latDeg, lonDeg)) {
        std::fprintf(stderr, "usage: terra trace --at <lat,lon> [--seed N] [--from Y0] [--to Y1 | --window W | --steps N] [--checkpoint FILE] [--disable a,b] [--allow-stale-physics] [--json]\n");
        return 2;
    }

    planet::GeologyPipelineConfig cfg;
    cfg.disabledProcesses = parseCsvList(args.text("disable", ""));
    const auto pipeline = planet::compileGeologyPipeline(cfg);
    if (!pipeline.valid) {
        std::fprintf(stderr, "trace pipeline error: %s\n", pipeline.error.c_str());
        return 1;
    }

    const int workerCount = std::max(1, int(args.number("workers", 4)));
    core::Workers workers(workerCount);
    const double windowYears = args.number("window", 50.0e6);
    const bool hasTo = args.has("to") || args.has("age");
    const double targetTo = args.has("to") ? args.number("to", 4.6e9) : args.number("age", 4.6e9);
    const double targetFrom = args.has("from") ? args.number("from", 0.0)
        : (args.has("checkpoint") ? -1.0 : std::max(0.0, targetTo - windowYears));

    std::string err;
    const double loadLimit = targetFrom >= 0.0 ? targetFrom : 1e20;
    auto loaded = resolvePlanetForForensics(args, loadLimit, &workers, err);
    if (!loaded) {
        std::fprintf(stderr, "trace error: %s\n", err.c_str());
        return 1;
    }
    planet::Planet& planet = loaded->planet;
    if (targetFrom > 0.0 && planet.time + 1.0 < targetFrom) {
        planet::advanceGeology(planet, targetFrom, &workers);
    }

    const double startAge = planet.time;
    const int explicitSteps = args.has("steps") ? std::max(1, int(args.number("steps", 1))) : 0;
    const double endAge = hasTo ? targetTo : (startAge + windowYears);
    const geometry::Vec3 targetU = latLonToUnit(latDeg, lonDeg);
    const bool backtraceEnd = !args.has("at-start") && !args.has("no-backtrace");

    // Optional lightweight velocity pass to back-trace exact Lagrangian origin from targetU at t1 -> t0.
    geometry::Vec3 lagU = targetU;
    std::vector<geometry::Vec3> lagTrajectory;
    if (backtraceEnd) {
        planet::Planet scout = planet;
        std::vector<StepVelRecord> velHistory;
        int scoutSteps = 0;
        while (true) {
            if (explicitSteps > 0) {
                if (scoutSteps >= explicitSteps) break;
                const double dt = planet::ensureNextGeologyStepYears(scout, scout.time + 1.0e8, &workers);
                if (dt <= 0.0) break;
                const auto st = planet::stepSingleGeologyWithPipeline(scout, dt, pipeline, nullptr, &workers);
                if (!st.committed) break;
                velHistory.push_back({st.committedDtYears, scout.lid.velocity});
                ++scoutSteps;
            } else {
                const double dt = planet::ensureNextGeologyStepYears(scout, endAge, &workers);
                if (dt <= 0.0 || scout.time + dt > endAge) break;
                const auto st = planet::stepSingleGeologyWithPipeline(scout, dt, pipeline, nullptr, &workers);
                if (!st.committed) break;
                velHistory.push_back({st.committedDtYears, scout.lid.velocity});
            }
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
    obs.eulerCell = grid::locateCellUnit(*planet.grid, targetU);
    obs.lagCell = grid::locateCellUnit(*planet.grid, lagU);
    const auto eulStart = sampleCellForensic(planet, obs.eulerCell);
    const auto lagStart = sampleCellForensic(planet, obs.lagCell);
    double lagStartLat = 0.0, lagStartLon = 0.0;
    unitToLatLon(lagU, lagStartLat, lagStartLon);

    int committedSteps = 0;
    int retries = 0;
    double maxRheoErr = 0.0, maxFlexRes = 0.0;
    while (true) {
        double dt = 0.0;
        if (explicitSteps > 0) {
            if (committedSteps >= explicitSteps) break;
            dt = planet::ensureNextGeologyStepYears(planet, planet.time + 1.0e8, &workers);
            if (dt <= 0.0) break;
        } else {
            dt = planet::ensureNextGeologyStepYears(planet, endAge, &workers);
            if (dt <= 0.0 || planet.time + dt > endAge) break;
        }
        if (size_t(committedSteps) < lagTrajectory.size()) {
            lagU = lagTrajectory[size_t(committedSteps)];
            obs.lagCell = grid::locateCellUnit(*planet.grid, lagU);
        }
        const auto st = planet::stepSingleGeologyWithPipeline(planet, dt, pipeline, &obs, &workers);
        if (!st.committed) {
            std::fprintf(stderr, "trace halted at t=%.4f Gyr (reason=%d)\n", planet.time * 1e-9, int(st.reason));
            break;
        }
        retries += st.retriesUsed;
        maxRheoErr = std::max(maxRheoErr, st.lastRheologyForceError);
        maxFlexRes = std::max(maxFlexRes, st.lastFlexureResidual);
        const auto stepCons = measureConservation(planet);
        if (stepCons.maxErr() >= obs.maxConsErr) {
            obs.maxConsErr = stepCons.maxErr();
            obs.worstStep = "step#" + std::to_string(committedSteps + 1);
        }
        ++committedSteps;
        if (lagTrajectory.empty()) {
            lagU = advectOnSphere(*planet.grid, planet.lid.velocity, lagU, st.committedDtYears, 1.0);
            obs.lagCell = grid::locateCellUnit(*planet.grid, lagU);
        } else if (size_t(committedSteps) < lagTrajectory.size()) {
            lagU = lagTrajectory[size_t(committedSteps)];
            obs.lagCell = grid::locateCellUnit(*planet.grid, lagU);
        }
    }

    const auto eulEnd = sampleCellForensic(planet, obs.eulerCell);
    const auto lagEnd = sampleCellForensic(planet, obs.lagCell);
    double lagEndLat = 0.0, lagEndLon = 0.0;
    unitToLatLon(lagU, lagEndLat, lagEndLon);
    const double driftKm = std::acos(std::clamp(geometry::dot(latLonToUnit(lagStartLat, lagStartLon), lagU), -1.0, 1.0))
                         * geometry::PlanetRadius * 1e-3;
    const auto endCons = measureConservation(planet);

    if (args.has("json")) {
        std::printf("{\n");
        std::printf("  \"source\": \"%s\",\n", jsonEscape(loaded->sourcePath).c_str());
        std::printf("  \"stalePhysics\": %s,\n", loaded->stalePhysicsLoaded ? "true" : "false");
        std::printf("  \"seed\": %llu,\n", static_cast<unsigned long long>(planet.seed));
        std::printf("  \"startAgeYears\": %.6g, \"endAgeYears\": %.6g, \"steps\": %d, \"retries\": %d, \"rolledBackAttempts\": %d,\n",
                    safeJsonNum(startAge), safeJsonNum(planet.time), committedSteps, retries, obs.rolledBackAttempts);
        std::printf("  \"euler\": {\"latDeg\": %.4f, \"lonDeg\": %.4f, \"cell\": %d, \"startElevM\": %.2f, \"endElevM\": %.2f, \"dElevM\": %.2f, \"dFelsicKm\": %.3f},\n",
                    safeJsonNum(latDeg), safeJsonNum(lonDeg), obs.eulerCell, safeJsonNum(eulStart.elevationM), safeJsonNum(eulEnd.elevationM),
                    safeJsonNum(eulEnd.elevationM - eulStart.elevationM), safeJsonNum(eulEnd.felsicKm - eulStart.felsicKm));
        std::printf("  \"lagrangian\": {\"startLat\": %.4f, \"startLon\": %.4f, \"endLat\": %.4f, \"endLon\": %.4f, \"driftKm\": %.1f, \"startElevM\": %.2f, \"endElevM\": %.2f, \"dElevM\": %.2f, \"dFelsicKm\": %.3f},\n",
                    safeJsonNum(lagStartLat), safeJsonNum(lagStartLon), safeJsonNum(lagEndLat), safeJsonNum(lagEndLon), safeJsonNum(driftKm),
                    safeJsonNum(lagStart.elevationM), safeJsonNum(lagEnd.elevationM), safeJsonNum(lagEnd.elevationM - lagStart.elevationM),
                    safeJsonNum(lagEnd.felsicKm - lagStart.felsicKm));
        std::printf("  \"maxConservationErr\": %.3e, \"worstStep\": \"%s\", \"endConservation\": {\"rock\": %.3e, \"water\": %.3e, \"carbon\": %.3e, \"calcium\": %.3e},\n",
                    safeJsonNum(obs.maxConsErr), jsonEscape(obs.worstStep).c_str(),
                    safeJsonNum(endCons.rock), safeJsonNum(endCons.water), safeJsonNum(endCons.carbon), safeJsonNum(endCons.calcium));
        std::printf("  \"stages\": [\n");
        for (size_t i = 0; i < obs.order.size(); ++i) {
            const auto& a = obs.accum.at(obs.order[i]);
            std::printf("    {\"id\": \"%s\", \"parent\": \"%s\", \"sub\": %s, \"calls\": %d, \"ms\": %.3f, "
                        "\"eulDElevM\": %.2f, \"eulDFelsicKm\": %.4f, \"eulDBasaltKm\": %.4f, \"eulDSedKm\": %.4f, \"eulDLandformM\": %.2f, "
                        "\"lagDElevM\": %.2f, \"lagDFelsicKm\": %.4f, \"lagDBasaltKm\": %.4f, \"lagDSedKm\": %.4f, \"lagDLandformM\": %.2f, "
                        "\"maxConsErr\": %.3e}%s\n",
                        jsonEscape(a.id).c_str(), jsonEscape(a.parent).c_str(), a.isSubStage ? "true" : "false", a.calls, double(a.totalUs) * 1e-3,
                        safeJsonNum(a.eulDElevM), safeJsonNum(a.eulDFelsicKm), safeJsonNum(a.eulDBasaltKm), safeJsonNum(a.eulDSedKm), safeJsonNum(a.eulDLandformM),
                        safeJsonNum(a.lagDElevM), safeJsonNum(a.lagDFelsicKm), safeJsonNum(a.lagDBasaltKm), safeJsonNum(a.lagDSedKm), safeJsonNum(a.lagDLandformM),
                        safeJsonNum(a.maxConsErr), (i + 1 < obs.order.size()) ? "," : "");
        }
        std::printf("  ]\n}\n");
        return 0;
    }

    std::printf("=== TERRA TRACE ===\n");
    std::printf("source=%s%s seed=%llu window=%.4f -> %.4f Gyr steps=%d retries=%d rolledBack=%d maxRheoErr=%.3g maxFlexRes=%.3g\n",
                loaded->sourcePath.c_str(), loaded->stalePhysicsLoaded ? " [STALE-PHYSICS]" : "",
                static_cast<unsigned long long>(planet.seed), startAge * 1e-9, planet.time * 1e-9,
                committedSteps, retries, obs.rolledBackAttempts, maxRheoErr, maxFlexRes);
    std::printf("eulerian  at=(%.3f, %.3f) cell=%d: elev %.1f -> %.1f (%+.1f m) | felsic %.2f -> %.2f (%+.3f km)\n",
                latDeg, lonDeg, obs.eulerCell, eulStart.elevationM, eulEnd.elevationM, eulEnd.elevationM - eulStart.elevationM,
                eulStart.felsicKm, eulEnd.felsicKm, eulEnd.felsicKm - eulStart.felsicKm);
    std::printf("lagrangian (%.3f,%.3f)->(%.3f,%.3f) drift=%.1f km: elev %.1f -> %.1f (%+.1f m) | felsic %.2f -> %.2f (%+.3f km)\n",
                lagStartLat, lagStartLon, lagEndLat, lagEndLon, driftKm,
                lagStart.elevationM, lagEnd.elevationM, lagEnd.elevationM - lagStart.elevationM,
                lagStart.felsicKm, lagEnd.felsicKm, lagEnd.felsicKm - lagStart.felsicKm);
    std::printf("conservation: peak=%.2e (%s) | end rock=%.2e water=%.2e carbon=%.2e calcium=%.2e\n\n",
                obs.maxConsErr, obs.worstStep.c_str(), endCons.rock, endCons.water, endCons.carbon, endCons.calcium);
    std::printf("%-30s %5s %8s | %9s %9s %9s | %9s %9s %9s | %9s\n",
                "stage", "calls", "time_ms", "eul_dElev", "eul_dFel", "eul_dLF", "lag_dElev", "lag_dFel", "lag_dLF", "consErr");
    for (const std::string& id : obs.order) {
        const auto& a = obs.accum.at(id);
        const std::string label = a.isSubStage ? ("  " + a.id) : a.id;
        std::printf("%-30s %5d %8.2f | %+9.1f %+9.3f %+9.1f | %+9.1f %+9.3f %+9.1f | %9.2e\n",
                    label.c_str(), a.calls, double(a.totalUs) * 1e-3,
                    a.eulDElevM, a.eulDFelsicKm, a.eulDLandformM,
                    a.lagDElevM, a.lagDFelsicKm, a.lagDLandformM, a.maxConsErr);
    }
    return 0;
}
