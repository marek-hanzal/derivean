#pragma once

#include "ForensicCheckpoint.hpp"
#include "ForensicSample.hpp"
#include "TraceObserver.hpp"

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
    double lagLocalDDamage{};
    double lagLocalDLF{};
    TransportDelta lagTransport{};
    ConservationErrors endCons{};
};

inline void printStringArrayJson(const std::vector<std::string>& items) {
    std::printf("[");
    for (size_t i = 0; i < items.size(); ++i)
        std::printf("%s\"%s\"", i > 0 ? ", " : "", jsonEscape(items[i]).c_str());
    std::printf("]");
}

inline void printTraceJson(const TraceReport& r, const TraceObserver& obs,
                           const std::vector<StepTimelineEntry>& timeline) {
    std::printf("{\n");
    std::printf("  \"status\": \"%s\", \"completed\": %s, \"haltReason\": \"%s\",\n",
                r.completed ? "ok" : "halted", r.completed ? "true" : "false", jsonEscape(r.haltReason).c_str());
    std::printf("  \"source\": \"%s\", \"stalePhysics\": %s, \"seed\": %llu,\n",
                jsonEscape(r.sourcePath).c_str(), r.stalePhysicsLoaded ? "true" : "false",
                static_cast<unsigned long long>(r.seed));
    std::printf("  \"disabledNodes\": "); printStringArrayJson(r.disabledNodes); std::printf(",\n");
    std::printf("  \"requestedFromYears\": %.17g, \"requestedToYears\": %.17g, \"requestedSteps\": %d,\n",
                safeJsonNum(r.requestedFromAge), safeJsonNum(r.requestedToAge), r.requestedSteps);
    std::printf("  \"startAgeYears\": %.17g, \"endAgeYears\": %.17g, \"residualYears\": %.6g, \"steps\": %d, \"retries\": %d, \"rolledBackAttempts\": %d,\n",
                safeJsonNum(r.startAge), safeJsonNum(r.endAge), safeJsonNum(r.residualYears),
                r.committedSteps, r.retries, r.rolledBackAttempts);
    std::printf("  \"solver\": {\"maxRheoErr\": %.4g, \"maxFlexRes\": %.3e, \"totalCrustSubsteps\": %d, \"maxCrustSubsteps\": %d},\n",
                safeJsonNum(r.maxRheoErr), safeJsonNum(r.maxFlexRes), r.totalCrustSubsteps, r.maxCrustSubsteps);
    std::printf("  \"euler\": {\"latDeg\": %.8f, \"lonDeg\": %.8f, \"cell\": %d, \"startElevM\": %.2f, \"endElevM\": %.2f, \"dElevM\": %.2f, \"dFelsicKm\": %.4f, \"dDamage\": %.4f},\n",
                safeJsonNum(r.latDeg), safeJsonNum(r.lonDeg), r.eulerCell, safeJsonNum(r.eulStart.elevationM),
                safeJsonNum(r.eulEnd.elevationM), safeJsonNum(r.eulEnd.elevationM - r.eulStart.elevationM),
                safeJsonNum(r.eulEnd.felsicKm - r.eulStart.felsicKm), safeJsonNum(r.eulEnd.damage - r.eulStart.damage));
    std::printf("  \"lagrangian\": {\"velocityApprox\": \"per-step-lid-velocity\", \"startLat\": %.6f, \"startLon\": %.6f, \"endLat\": %.6f, \"endLon\": %.6f, \"driftKm\": %.1f, "
                "\"startElevM\": %.2f, \"endElevM\": %.2f, \"dElevM\": %.2f, \"localTendencyDElevM\": %.2f, \"cellShiftTransportDElevM\": %.2f, "
                "\"dFelsicKm\": %.4f, \"localTendencyDFelsicKm\": %.4f, \"cellShiftTransportDFelsicKm\": %.4f, "
                "\"dDamage\": %.4f, \"localTendencyDDamage\": %.4f, \"cellShiftTransportDDamage\": %.4f, "
                "\"dLandformM\": %.2f, \"localTendencyDLandformM\": %.2f, \"cellShiftTransportDLandformM\": %.2f},\n",
                safeJsonNum(r.lagStartLat), safeJsonNum(r.lagStartLon), safeJsonNum(r.lagEndLat), safeJsonNum(r.lagEndLon), safeJsonNum(r.driftKm),
                safeJsonNum(r.lagStart.elevationM), safeJsonNum(r.lagEnd.elevationM), safeJsonNum(r.lagEnd.elevationM - r.lagStart.elevationM),
                safeJsonNum(r.lagLocalDElev), safeJsonNum(r.lagTransport.dElevM),
                safeJsonNum(r.lagEnd.felsicKm - r.lagStart.felsicKm), safeJsonNum(r.lagLocalDFelsic), safeJsonNum(r.lagTransport.dFelsicKm),
                safeJsonNum(r.lagEnd.damage - r.lagStart.damage), safeJsonNum(r.lagLocalDDamage), safeJsonNum(r.lagTransport.dDamage),
                safeJsonNum(r.lagEnd.landformReliefM - r.lagStart.landformReliefM), safeJsonNum(r.lagLocalDLF), safeJsonNum(r.lagTransport.dLandformM));
    std::printf("  \"maxConservationErr\": %.3e, \"worstStep\": \"%s\", \"endConservation\": {\"rock\": %.3e, \"water\": %.3e, \"carbon\": %.3e, \"calcium\": %.3e},\n",
                safeJsonNum(obs.maxConsErr), jsonEscape(obs.worstStep).c_str(),
                safeJsonNum(r.endCons.rock), safeJsonNum(r.endCons.water), safeJsonNum(r.endCons.carbon), safeJsonNum(r.endCons.calcium));
    std::printf("  \"stages\": [\n");
    for (size_t i = 0; i < obs.order.size(); ++i) {
        const auto& a = obs.accum.at(obs.order[i]);
        std::printf("    {\"id\": \"%s\", \"parent\": \"%s\", \"sub\": %s, \"calls\": %d, \"ms\": %.3f, "
                    "\"eulDElevM\": %.2f, \"eulDFelsicKm\": %.4f, \"eulDBasaltKm\": %.4f, \"eulDSedKm\": %.4f, \"eulDDamage\": %.4f, \"eulDLandformM\": %.2f, "
                    "\"lagDElevM\": %.2f, \"lagDFelsicKm\": %.4f, \"lagDBasaltKm\": %.4f, \"lagDSedKm\": %.4f, \"lagDDamage\": %.4f, \"lagDLandformM\": %.2f, "
                    "\"maxConsErr\": %.3e}%s\n",
                    jsonEscape(a.id).c_str(), jsonEscape(a.parent).c_str(), a.isSubStage ? "true" : "false", a.calls, double(a.totalUs) * 1e-3,
                    safeJsonNum(a.eulDElevM), safeJsonNum(a.eulDFelsicKm), safeJsonNum(a.eulDBasaltKm), safeJsonNum(a.eulDSedKm), safeJsonNum(a.eulDDamage), safeJsonNum(a.eulDLandformM),
                    safeJsonNum(a.lagDElevM), safeJsonNum(a.lagDFelsicKm), safeJsonNum(a.lagDBasaltKm), safeJsonNum(a.lagDSedKm), safeJsonNum(a.lagDDamage), safeJsonNum(a.lagDLandformM),
                    safeJsonNum(a.maxConsErr), (i + 1 < obs.order.size()) ? "," : "");
    }
    std::printf("  ],\n  \"timeline\": [\n");
    for (size_t i = 0; i < timeline.size(); ++i) {
        const auto& t = timeline[i];
        std::printf("    {\"step\": %d, \"ageYears\": %.17g, \"dtYears\": %.6g, \"eulDElevM\": %.2f, \"lagCell\": %d, "
                    "\"lagLat\": %.4f, \"lagLon\": %.4f, \"lagLocalDElevM\": %.2f, \"lagTransportDElevM\": %.2f, "
                    "\"topStage\": \"%s\", \"topStageDElevM\": %.2f, \"crustSubsteps\": %d, \"consErr\": %.3e}%s\n",
                    t.step, safeJsonNum(t.ageYears), safeJsonNum(t.dtYears), safeJsonNum(t.eulDElevM), t.lagCell,
                    safeJsonNum(t.lagLatDeg), safeJsonNum(t.lagLonDeg), safeJsonNum(t.lagLocalDElevM), safeJsonNum(t.lagTransportDElevM),
                    jsonEscape(t.topStage).c_str(), safeJsonNum(t.topStageDElevM), t.crustSubsteps, safeJsonNum(t.consErr),
                    (i + 1 < timeline.size()) ? "," : "");
    }
    std::printf("  ]\n}\n");
}

inline void printTraceText(const TraceReport& r, const TraceObserver& obs) {
    std::printf("=== TERRA TRACE ===\n");
    std::printf("status=%s%s source=%s%s seed=%llu window=%.6f -> %.6f Gyr (residual=%.0f yr) steps=%d retries=%d rolledBack=%d crustSubsteps=%d(max=%d) maxRheoErr=%.3g maxFlexRes=%.3g\n",
                r.completed ? "ok" : "halted", r.haltReason.empty() ? "" : ("(" + r.haltReason + ")").c_str(),
                r.sourcePath.c_str(), r.stalePhysicsLoaded ? " [STALE-PHYSICS]" : "",
                static_cast<unsigned long long>(r.seed), r.startAge * 1e-9, r.endAge * 1e-9, r.residualYears,
                r.committedSteps, r.retries, r.rolledBackAttempts, r.totalCrustSubsteps, r.maxCrustSubsteps, r.maxRheoErr, r.maxFlexRes);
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
