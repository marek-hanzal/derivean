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
    double eulDElevM{}, eulDFelsicKm{}, eulDBasaltKm{}, eulDSedKm{}, eulDBasaltSedKm{}, eulDDamage{}, eulDLandformM{}, eulDChannelM{};
    double lagDElevM{}, lagDFelsicKm{}, lagDBasaltKm{}, lagDSedKm{}, lagDBasaltSedKm{}, lagDDamage{}, lagDLandformM{}, lagDChannelM{};
    double maxConsErr{};
};

struct TransportDelta {
    double dElevM{}, dFelsicKm{}, dBasaltKm{}, dSedKm{}, dBasaltSedKm{}, dDamage{}, dLandformM{}, dChannelM{};

    void add(const CellForensicSample& before, const CellForensicSample& after) noexcept {
        dElevM += (after.elevationM - before.elevationM);
        dFelsicKm += (after.felsicKm - before.felsicKm);
        dBasaltKm += (after.basaltKm - before.basaltKm);
        dSedKm += (after.sedimentKm - before.sedimentKm);
        dBasaltSedKm += (after.basaltSedimentKm - before.basaltSedimentKm);
        dDamage += (after.damage - before.damage);
        dLandformM += (after.landformReliefM - before.landformReliefM);
        dChannelM += (after.channelReliefM - before.channelReliefM);
    }
};

struct TimelineStageDelta {
    std::string id;
    std::string parent;
    bool sub{false};
    double eulDElevM{}, eulDFelsicKm{}, eulDBasaltKm{}, eulDSedKm{}, eulDBasaltSedKm{}, eulDDamage{}, eulDLandformM{}, eulDChannelM{};
    double lagDElevM{}, lagDFelsicKm{}, lagDBasaltKm{}, lagDSedKm{}, lagDBasaltSedKm{}, lagDDamage{}, lagDLandformM{}, lagDChannelM{};
};

struct StepTimelineEntry {
    int step{};
    double ageYears{};
    double dtYears{};
    int eulCell{-1};
    double eulDElevM{}, eulDLandformM{}, eulDChannelM{};
    int lagCell{-1};
    double lagLatDeg{}, lagLonDeg{};
    double lagLocalDElevM{}, lagTransportDElevM{};
    std::string topStage;
    double topStageDElevM{};
    int crustSubsteps{};
    double rheoErr{}, flexRes{}, consErr{};
    std::vector<TimelineStageDelta> stages;
};

struct TraceObserver final : planet::GeologyObserver {
    int eulerCell{-1};
    int lagCell{-1};
    geometry::Vec3 eulerU{};
    geometry::Vec3 lagU{};
    std::vector<std::string> order;
    std::map<std::string, StageDeltaAccum> accum;
    std::vector<std::string> attemptOrder;
    std::map<std::string, StageDeltaAccum> attemptAccum;
    struct Pending { CellForensicSample eulBefore, lagBefore; };
    std::vector<Pending> stack;
    int rolledBackAttempts{0};
    double maxConsErr{0.0};
    std::string worstStep;

    double lastStepEulDElevM{}, lastStepEulDLandformM{}, lastStepEulDChannelM{}, lastStepLagLocalDElevM{};
    std::string lastStepTopStage;
    double lastStepTopStageDElevM{};
    std::vector<TimelineStageDelta> lastStepStages;

    static bool isSignificantDelta(const StageDeltaAccum& s) noexcept {
        return std::abs(s.eulDElevM) > 1e-6 || std::abs(s.lagDElevM) > 1e-6
            || std::abs(s.eulDLandformM) > 1e-6 || std::abs(s.lagDLandformM) > 1e-6
            || std::abs(s.eulDChannelM) > 1e-6 || std::abs(s.lagDChannelM) > 1e-6
            || std::abs(s.eulDFelsicKm) > 1e-7 || std::abs(s.lagDFelsicKm) > 1e-7
            || std::abs(s.eulDBasaltKm) > 1e-7 || std::abs(s.lagDBasaltKm) > 1e-7
            || std::abs(s.eulDSedKm) > 1e-7 || std::abs(s.lagDSedKm) > 1e-7
            || std::abs(s.eulDBasaltSedKm) > 1e-7 || std::abs(s.lagDBasaltSedKm) > 1e-7
            || std::abs(s.eulDDamage) > 1e-6 || std::abs(s.lagDDamage) > 1e-6;
    }

    void onAttemptBegin(const planet::Planet&, double, int) noexcept override {
        stack.clear(); attemptOrder.clear(); attemptAccum.clear();
    }

    void beforeNode(const planet::Planet& planet, const planet::GeologyNodeEvent& ev) noexcept override {
        if (!ev.executed) return;
        const std::string key(ev.nodeId);
        if (attemptAccum.find(key) == attemptAccum.end()) {
            attemptOrder.push_back(key);
            StageDeltaAccum rec;
            rec.id = key; rec.parent = std::string(ev.parentId); rec.isSubStage = ev.isSubStage;
            attemptAccum.emplace(key, std::move(rec));
        }
        stack.push_back({
            sampleCellForensic(planet, eulerCell, eulerU, ev.stagedLandform),
            sampleCellForensic(planet, lagCell, lagU, ev.stagedLandform),
        });
    }

    void afterNode(const planet::Planet& planet, const planet::GeologyNodeEvent& ev) noexcept override {
        if (!ev.executed || stack.empty()) return;
        const Pending prev = stack.back();
        stack.pop_back();
        const auto eulAfter = sampleCellForensic(planet, eulerCell, eulerU, ev.stagedLandform);
        const auto lagAfter = sampleCellForensic(planet, lagCell, lagU, ev.stagedLandform);

        auto& a = attemptAccum.at(std::string(ev.nodeId));
        ++a.calls;
        a.totalUs += ev.elapsedUs;
        a.eulDElevM += (eulAfter.elevationM - prev.eulBefore.elevationM);
        a.eulDFelsicKm += (eulAfter.felsicKm - prev.eulBefore.felsicKm);
        a.eulDBasaltKm += (eulAfter.basaltKm - prev.eulBefore.basaltKm);
        a.eulDSedKm += (eulAfter.sedimentKm - prev.eulBefore.sedimentKm);
        a.eulDBasaltSedKm += (eulAfter.basaltSedimentKm - prev.eulBefore.basaltSedimentKm);
        a.eulDDamage += (eulAfter.damage - prev.eulBefore.damage);
        a.eulDLandformM += (eulAfter.landformReliefM - prev.eulBefore.landformReliefM);
        a.eulDChannelM += (eulAfter.channelReliefM - prev.eulBefore.channelReliefM);
        a.lagDElevM += (lagAfter.elevationM - prev.lagBefore.elevationM);
        a.lagDFelsicKm += (lagAfter.felsicKm - prev.lagBefore.felsicKm);
        a.lagDBasaltKm += (lagAfter.basaltKm - prev.lagBefore.basaltKm);
        a.lagDSedKm += (lagAfter.sedimentKm - prev.lagBefore.sedimentKm);
        a.lagDBasaltSedKm += (lagAfter.basaltSedimentKm - prev.lagBefore.basaltSedimentKm);
        a.lagDDamage += (lagAfter.damage - prev.lagBefore.damage);
        a.lagDLandformM += (lagAfter.landformReliefM - prev.lagBefore.landformReliefM);
        a.lagDChannelM += (lagAfter.channelReliefM - prev.lagBefore.channelReliefM);
        if (!ev.isSubStage) a.maxConsErr = std::max(a.maxConsErr, measureConservation(planet).maxErr());
    }

    void onAttemptEnd(const planet::Planet&, bool committed) noexcept override {
        stack.clear();
        if (!committed) {
            ++rolledBackAttempts; attemptOrder.clear(); attemptAccum.clear();
            return;
        }
        lastStepEulDElevM = 0.0; lastStepEulDLandformM = 0.0; lastStepEulDChannelM = 0.0;
        lastStepLagLocalDElevM = 0.0; lastStepTopStage.clear(); lastStepTopStageDElevM = 0.0;
        lastStepStages.clear();
        for (const std::string& key : attemptOrder) {
            const auto& src = attemptAccum.at(key);
            if (!src.isSubStage) {
                lastStepEulDElevM += src.eulDElevM;
                lastStepEulDLandformM += src.eulDLandformM;
                lastStepEulDChannelM += src.eulDChannelM;
                lastStepLagLocalDElevM += src.lagDElevM;
                if (std::abs(src.lagDElevM) > std::abs(lastStepTopStageDElevM)) {
                    lastStepTopStage = src.id; lastStepTopStageDElevM = src.lagDElevM;
                }
            }
            if (isSignificantDelta(src)) {
                lastStepStages.push_back({
                    src.id, src.parent, src.isSubStage,
                    src.eulDElevM, src.eulDFelsicKm, src.eulDBasaltKm, src.eulDSedKm, src.eulDBasaltSedKm, src.eulDDamage, src.eulDLandformM, src.eulDChannelM,
                    src.lagDElevM, src.lagDFelsicKm, src.lagDBasaltKm, src.lagDSedKm, src.lagDBasaltSedKm, src.lagDDamage, src.lagDLandformM, src.lagDChannelM,
                });
            }
            auto it = accum.find(key);
            if (it == accum.end()) {
                order.push_back(key);
                accum.emplace(key, src);
            } else {
                auto& dst = it->second;
                dst.calls += src.calls; dst.totalUs += src.totalUs;
                dst.eulDElevM += src.eulDElevM; dst.eulDFelsicKm += src.eulDFelsicKm;
                dst.eulDBasaltKm += src.eulDBasaltKm; dst.eulDSedKm += src.eulDSedKm; dst.eulDBasaltSedKm += src.eulDBasaltSedKm;
                dst.eulDDamage += src.eulDDamage; dst.eulDLandformM += src.eulDLandformM; dst.eulDChannelM += src.eulDChannelM;
                dst.lagDElevM += src.lagDElevM; dst.lagDFelsicKm += src.lagDFelsicKm;
                dst.lagDBasaltKm += src.lagDBasaltKm; dst.lagDSedKm += src.lagDSedKm; dst.lagDBasaltSedKm += src.lagDBasaltSedKm;
                dst.lagDDamage += src.lagDDamage; dst.lagDLandformM += src.lagDLandformM; dst.lagDChannelM += src.lagDChannelM;
                dst.maxConsErr = std::max(dst.maxConsErr, src.maxConsErr);
            }
        }
        attemptOrder.clear();
        attemptAccum.clear();
    }
};

} // namespace derivean::forensic
