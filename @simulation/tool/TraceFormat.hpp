#pragma once

#include "ForensicCheckpoint.hpp"
#include "ForensicSample.hpp"
#include "TraceObserver.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace derivean::forensic {

struct TraceReport {
    bool completed{true};
    std::string haltReason;
    std::string sourcePath;
    bool stalePhysicsLoaded{false};
    uint64_t seed{};
    std::vector<std::string> disabledNodes;
    double requestedFromAge{};
    double startAge{};
    double requestedToAge{};
    double endAge{};
    double residualYears{};
    int requestedSteps{};
    int committedSteps{};
    int retries{};
    int rolledBackAttempts{};
    int totalCrustSubsteps{};
    int maxCrustSubsteps{};
    double maxRheoErr{};
    double maxFlexRes{};
    double maxHydroDeltaM{};
    double latDeg{};
    double lonDeg{};
    int eulerCell{};
    CellForensicSample eulStart{};
    CellForensicSample eulEnd{};
    double lagStartLat{};
    double lagStartLon{};
    double lagEndLat{};
    double lagEndLon{};
    double driftKm{};
    CellForensicSample lagStart{};
    CellForensicSample lagEnd{};
    double lagLocalDElev{};
    double lagLocalDFelsic{};
    double lagLocalDBasalt{};
    double lagLocalDSed{};
    double lagLocalDBasaltSed{};
    double lagLocalDDamage{};
    double lagLocalDLF{};
    double lagLocalDChan{};
    TransportDelta lagTransport{};
    ConservationErrors endCons{};
};

inline void printTraceJson(const TraceReport& r, const TraceObserver& obs,
                           const std::vector<StepTimelineEntry>& timeline) {
    using json = nlohmann::ordered_json;
    const auto num = [](double v) noexcept { return std::isfinite(v) ? v : 0.0; };
    json stages = json::array();
    for (const std::string& id : obs.order) {
        const auto& a = obs.accum.at(id);
        stages.push_back({
            {"id", a.id}, {"parent", a.parent}, {"sub", a.isSubStage}, {"calls", a.calls}, {"ms", double(a.totalUs) * 1e-3},
            {"eulDElevM", num(a.eulDElevM)}, {"eulDFelsicKm", num(a.eulDFelsicKm)}, {"eulDBasaltKm", num(a.eulDBasaltKm)},
            {"eulDSedKm", num(a.eulDSedKm)}, {"eulDBasaltSedKm", num(a.eulDBasaltSedKm)},
            {"eulDDamage", num(a.eulDDamage)}, {"eulDLandformM", num(a.eulDLandformM)},
            {"eulDChannelM", num(a.eulDChannelM)},
            {"lagDElevM", num(a.lagDElevM)}, {"lagDFelsicKm", num(a.lagDFelsicKm)}, {"lagDBasaltKm", num(a.lagDBasaltKm)},
            {"lagDSedKm", num(a.lagDSedKm)}, {"lagDBasaltSedKm", num(a.lagDBasaltSedKm)},
            {"lagDDamage", num(a.lagDDamage)}, {"lagDLandformM", num(a.lagDLandformM)},
            {"lagDChannelM", num(a.lagDChannelM)},
            {"maxConsErr", num(a.maxConsErr)},
        });
    }
    json tl = json::array();
    for (const auto& t : timeline) {
        json stepStages = json::array();
        for (const auto& sd : t.stages) {
            stepStages.push_back({
                {"id", sd.id}, {"parent", sd.parent}, {"sub", sd.sub},
                {"eulDElevM", num(sd.eulDElevM)}, {"eulDFelsicKm", num(sd.eulDFelsicKm)},
                {"eulDBasaltKm", num(sd.eulDBasaltKm)}, {"eulDSedKm", num(sd.eulDSedKm)}, {"eulDBasaltSedKm", num(sd.eulDBasaltSedKm)},
                {"eulDDamage", num(sd.eulDDamage)}, {"eulDLandformM", num(sd.eulDLandformM)}, {"eulDChannelM", num(sd.eulDChannelM)},
                {"lagDElevM", num(sd.lagDElevM)}, {"lagDFelsicKm", num(sd.lagDFelsicKm)},
                {"lagDBasaltKm", num(sd.lagDBasaltKm)}, {"lagDSedKm", num(sd.lagDSedKm)}, {"lagDBasaltSedKm", num(sd.lagDBasaltSedKm)},
                {"lagDDamage", num(sd.lagDDamage)}, {"lagDLandformM", num(sd.lagDLandformM)}, {"lagDChannelM", num(sd.lagDChannelM)},
            });
        }
        tl.push_back({
            {"step", t.step}, {"ageYears", num(t.ageYears)}, {"dtYears", num(t.dtYears)},
            {"eulDElevM", num(t.eulDElevM)}, {"eulDLandformM", num(t.eulDLandformM)}, {"eulDChannelM", num(t.eulDChannelM)},
            {"lagCell", t.lagCell}, {"lagLat", num(t.lagLatDeg)}, {"lagLon", num(t.lagLonDeg)},
            {"lagLocalDElevM", num(t.lagLocalDElevM)}, {"lagTransportDElevM", num(t.lagTransportDElevM)},
            {"topStage", t.topStage}, {"topStageDElevM", num(t.topStageDElevM)},
            {"crustSubsteps", t.crustSubsteps}, {"consErr", num(t.consErr)},
            {"stages", std::move(stepStages)},
        });
    }
    const json j = {
        {"status", r.completed ? "ok" : "halted"},
        {"completed", r.completed},
        {"haltReason", r.haltReason},
        {"source", r.sourcePath},
        {"stalePhysics", r.stalePhysicsLoaded},
        {"seed", r.seed},
        {"disabledNodes", r.disabledNodes},
        {"requestedFromYears", num(r.requestedFromAge)},
        {"requestedToYears", num(r.requestedToAge)},
        {"requestedSteps", r.requestedSteps},
        {"startAgeYears", num(r.startAge)},
        {"endAgeYears", num(r.endAge)},
        {"residualYears", num(r.residualYears)},
        {"steps", r.committedSteps},
        {"retries", r.retries},
        {"rolledBackAttempts", r.rolledBackAttempts},
        {"solver", {
            {"maxRheoErr", num(r.maxRheoErr)}, {"maxFlexRes", num(r.maxFlexRes)},
            {"maxHydroCoupledDeltaM", num(r.maxHydroDeltaM)},
            {"totalCrustSubsteps", r.totalCrustSubsteps}, {"maxCrustSubsteps", r.maxCrustSubsteps},
        }},
        {"euler", {
            {"latDeg", num(r.latDeg)}, {"lonDeg", num(r.lonDeg)}, {"cell", r.eulerCell},
            {"startElevM", num(r.eulStart.elevationM)}, {"endElevM", num(r.eulEnd.elevationM)},
            {"dElevM", num(r.eulEnd.elevationM - r.eulStart.elevationM)},
            {"dFelsicKm", num(r.eulEnd.felsicKm - r.eulStart.felsicKm)},
            {"dBasaltKm", num(r.eulEnd.basaltKm - r.eulStart.basaltKm)},
            {"dSedKm", num(r.eulEnd.sedimentKm - r.eulStart.sedimentKm)},
            {"dBasaltSedKm", num(r.eulEnd.basaltSedimentKm - r.eulStart.basaltSedimentKm)},
            {"dDamage", num(r.eulEnd.damage - r.eulStart.damage)},
        }},
        {"lagrangian", {
            {"velocityApprox", "per-step-lid-velocity"},
            {"startLat", num(r.lagStartLat)}, {"startLon", num(r.lagStartLon)},
            {"endLat", num(r.lagEndLat)}, {"endLon", num(r.lagEndLon)}, {"driftKm", num(r.driftKm)},
            {"startElevM", num(r.lagStart.elevationM)}, {"endElevM", num(r.lagEnd.elevationM)},
            {"dElevM", num(r.lagEnd.elevationM - r.lagStart.elevationM)},
            {"localTendencyDElevM", num(r.lagLocalDElev)}, {"cellShiftTransportDElevM", num(r.lagTransport.dElevM)},
            {"dFelsicKm", num(r.lagEnd.felsicKm - r.lagStart.felsicKm)},
            {"localTendencyDFelsicKm", num(r.lagLocalDFelsic)}, {"cellShiftTransportDFelsicKm", num(r.lagTransport.dFelsicKm)},
            {"dBasaltKm", num(r.lagEnd.basaltKm - r.lagStart.basaltKm)},
            {"localTendencyDBasaltKm", num(r.lagLocalDBasalt)}, {"cellShiftTransportDBasaltKm", num(r.lagTransport.dBasaltKm)},
            {"dSedKm", num(r.lagEnd.sedimentKm - r.lagStart.sedimentKm)},
            {"localTendencyDSedKm", num(r.lagLocalDSed)}, {"cellShiftTransportDSedKm", num(r.lagTransport.dSedKm)},
            {"dBasaltSedKm", num(r.lagEnd.basaltSedimentKm - r.lagStart.basaltSedimentKm)},
            {"localTendencyDBasaltSedKm", num(r.lagLocalDBasaltSed)}, {"cellShiftTransportDBasaltSedKm", num(r.lagTransport.dBasaltSedKm)},
            {"dDamage", num(r.lagEnd.damage - r.lagStart.damage)},
            {"localTendencyDDamage", num(r.lagLocalDDamage)}, {"cellShiftTransportDDamage", num(r.lagTransport.dDamage)},
            {"dLandformM", num(r.lagEnd.landformReliefM - r.lagStart.landformReliefM)},
            {"localTendencyDLandformM", num(r.lagLocalDLF)}, {"cellShiftTransportDLandformM", num(r.lagTransport.dLandformM)},
            {"dChannelM", num(r.lagEnd.channelReliefM - r.lagStart.channelReliefM)},
            {"localTendencyDChannelM", num(r.lagLocalDChan)}, {"cellShiftTransportDChannelM", num(r.lagTransport.dChannelM)},
        }},
        {"maxConservationErr", num(obs.maxConsErr)},
        {"worstStep", obs.worstStep},
        {"endConservation", {{"rock", num(r.endCons.rock)}, {"water", num(r.endCons.water)}, {"carbon", num(r.endCons.carbon)}, {"calcium", num(r.endCons.calcium)}}},
        {"stages", std::move(stages)},
        {"timeline", std::move(tl)},
    };
    std::puts(j.dump(2).c_str());
}

inline void printTraceText(const TraceReport& r, const TraceObserver& obs) {
    std::printf("=== TERRA TRACE ===\n");
    std::printf("status=%s%s source=%s%s seed=%llu window=%.6f -> %.6f Gyr (residual=%.0f yr) steps=%d retries=%d rolledBack=%d crustSubsteps=%d(max=%d) maxRheoErr=%.3g maxFlexRes=%.3g maxHydroDelta=%.3g m\n",
                r.completed ? "ok" : "halted", r.haltReason.empty() ? "" : ("(" + r.haltReason + ")").c_str(),
                r.sourcePath.c_str(), r.stalePhysicsLoaded ? " [STALE-PHYSICS]" : "",
                static_cast<unsigned long long>(r.seed), r.startAge * 1e-9, r.endAge * 1e-9, r.residualYears,
                r.committedSteps, r.retries, r.rolledBackAttempts, r.totalCrustSubsteps, r.maxCrustSubsteps,
                r.maxRheoErr, r.maxFlexRes, r.maxHydroDeltaM);
    if (!r.disabledNodes.empty()) {
        std::printf("disabledNodes=");
        for (size_t i = 0; i < r.disabledNodes.size(); ++i) std::printf("%s%s", i > 0 ? "," : "", r.disabledNodes[i].c_str());
        std::printf("\n");
    }
    std::printf("eulerian  at=(%.6f, %.6f) cell=%d: elev %.1f -> %.1f (%+.1f m) | felsic %.2f -> %.2f (%+.3f km) | dmg %+.4f\n",
                r.latDeg, r.lonDeg, r.eulerCell, r.eulStart.elevationM, r.eulEnd.elevationM, r.eulEnd.elevationM - r.eulStart.elevationM,
                r.eulStart.felsicKm, r.eulEnd.felsicKm, r.eulEnd.felsicKm - r.eulStart.felsicKm, r.eulEnd.damage - r.eulStart.damage);
    std::printf("lagrangian (%.3f,%.3f)->(%.3f,%.3f) drift=%.1f km [per-step lid.velocity]: total=%+.1f m = local(%+.1f m) + cellShift(%+.1f m) | felsic total=%+.3f = local(%+.3f) + shift(%+.3f km)\n",
                r.lagStartLat, r.lagStartLon, r.lagEndLat, r.lagEndLon, r.driftKm,
                r.lagEnd.elevationM - r.lagStart.elevationM, r.lagLocalDElev, r.lagTransport.dElevM,
                r.lagEnd.felsicKm - r.lagStart.felsicKm, r.lagLocalDFelsic, r.lagTransport.dFelsicKm);
    std::printf("conservation: peak=%.2e (%s) | end rock=%.2e water=%.2e carbon=%.2e calcium=%.2e\n\n",
                obs.maxConsErr, obs.worstStep.c_str(), r.endCons.rock, r.endCons.water, r.endCons.carbon, r.endCons.calcium);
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
}

} // namespace derivean::forensic
