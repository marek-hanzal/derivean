#pragma once

#include "ForensicSample.hpp"
#include "planet/type/GeologyPipeline.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

namespace derivean::forensic {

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

struct TransportDelta {
    double dElevM{};
    double dFelsicKm{};
    double dBasaltKm{};
    double dSedKm{};
    double dDamage{};
    double dLandformM{};

    void add(const CellForensicSample& before, const CellForensicSample& after) noexcept {
        dElevM += (after.elevationM - before.elevationM);
        dFelsicKm += (after.felsicKm - before.felsicKm);
        dBasaltKm += (after.basaltKm - before.basaltKm);
        dSedKm += (after.sedimentKm - before.sedimentKm);
        dDamage += (after.damage - before.damage);
        dLandformM += (after.landformReliefM - before.landformReliefM);
    }
};

struct StepTimelineEntry {
    int step{};
    double ageYears{};
    double dtYears{};
    int eulCell{-1};
    double eulDElevM{};
    int lagCell{-1};
    double lagLatDeg{};
    double lagLonDeg{};
    double lagLocalDElevM{};
    double lagTransportDElevM{};
    std::string topStage;
    double topStageDElevM{};
    int crustSubsteps{};
    double rheoErr{};
    double flexRes{};
    double consErr{};
};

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

    // Last committed step summary for per-commit timeline attribution.
    double lastStepEulDElevM{};
    double lastStepLagLocalDElevM{};
    std::string lastStepTopStage;
    double lastStepTopStageDElevM{};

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
        stack.push_back({
            sampleCellForensic(planet, eulerCell, ev.stagedLandform),
            sampleCellForensic(planet, lagCell, ev.stagedLandform),
        });
    }

    void afterNode(const planet::Planet& planet, const planet::GeologyNodeEvent& ev) noexcept override {
        if (!ev.executed || stack.empty()) return;
        const Pending prev = stack.back();
        stack.pop_back();
        const auto eulAfter = sampleCellForensic(planet, eulerCell, ev.stagedLandform);
        const auto lagAfter = sampleCellForensic(planet, lagCell, ev.stagedLandform);

        auto& a = attemptAccum.at(std::string(ev.nodeId));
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
            a.maxConsErr = std::max(a.maxConsErr, measureConservation(planet).maxErr());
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
        lastStepEulDElevM = 0.0;
        lastStepLagLocalDElevM = 0.0;
        lastStepTopStage.clear();
        lastStepTopStageDElevM = 0.0;
        for (const std::string& key : attemptOrder) {
            const auto& src = attemptAccum.at(key);
            if (!src.isSubStage) {
                lastStepEulDElevM += src.eulDElevM;
                lastStepLagLocalDElevM += src.lagDElevM;
                if (std::abs(src.lagDElevM) > std::abs(lastStepTopStageDElevM)) {
                    lastStepTopStage = src.id;
                    lastStepTopStageDElevM = src.lagDElevM;
                }
            }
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

} // namespace derivean::forensic
