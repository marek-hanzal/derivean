#pragma once

#include "planet/fn/GeologyPipeline.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "profile/fn/StageTrace.hpp"
#include "profile/fn/StepProfile.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <string_view>
#include <vector>

namespace derivean::planet::detail {

struct GeologyStepContext {
    double previous{};
    double potential{};
    double surface{};
    double stepOutgassedMol{};
    double priorEroded{};
    double priorFresh{};
    double priorSurf{};
    double beforeHydration{};
    double capCarbMol{};
    tectonics::LidHeat lidHeat{};
    bool wasWet{false};
    bool deferOutgas{false};
    bool wasSnowball{false};
    bool snowballTerminated{false};
    bool weathered{false};
    bool hasDryOrFresh{false};
    bool hasStepRiverExchange{false};
    bool windMoved{false};
    bool hydrationMutated{false};
    bool impacted{false};
    bool postGeomChanged{false};
};

struct StepExec {
    Planet& planet;
    double dtYears{};
    core::Workers* workers{nullptr};
    tectonics::TectonicsScratch* tectonicsScratch{nullptr};
    spectral::SpectralWorkspace* spectralWs{nullptr};
    MantleFeedbackScratch& feedback;
    GeologyFaultKind fault{GeologyFaultKind::None};
    profile::StepProfile* prof{nullptr};
    const CompiledGeologyPipeline& plan;
    GeologyObserver* observer{nullptr};
    GeologicalStepAttempt& attempt;
    GeologyStepContext ctx{};
    std::vector<tectonics::SurfaceExchange>& stepRiverExchange;
    std::vector<tectonics::SurfaceExchange>& stepWindExchange;

    void settleWater(bool fastDrawdown) const {
        settlePlanetStandingWater(planet, prof, workers, fastDrawdown);
    }

    bool checkFlex(const isostasy::FlexureSolveStatus& st) const {
        if (!std::isfinite(st.relativeResidual) || st.relativeResidual > attempt.flexureResidual)
            attempt.flexureResidual = st.relativeResidual;
        if (!std::isfinite(st.coupledWaterDeltaM) || st.coupledWaterDeltaM > attempt.hydroCoupledDeltaM)
            attempt.hydroCoupledDeltaM = st.coupledWaterDeltaM;
        if (!st.converged) {
            attempt.ok = false;
            attempt.reason = GeologyFailureReason::FlexureDidNotConverge;
            return false;
        }
        if (!st.coupledConverged) {
            attempt.ok = false;
            attempt.reason = GeologyFailureReason::HydroIsostaticDidNotConverge;
            return false;
        }
        return true;
    }
};

struct NodeBinding {
    std::string_view id{};
    bool (*shouldRun)(const StepExec&) noexcept {nullptr};
    void (*execute)(StepExec&) {nullptr};
};

inline bool alwaysRun(const StepExec&) noexcept { return true; }

struct ObserverStageBridge final : profile::StageTraceSink {
    ObserverStageBridge(const Planet* p, GeologyObserver* obs, double dt) noexcept
        : planet(p), observer(obs), dtYears(dt) {}
    const Planet* planet{nullptr};
    GeologyObserver* observer{nullptr};
    double dtYears{0.0};

    static const landform::Landform* asLandform(profile::StagePayloadKind kind, const void* payload) noexcept {
        return kind == profile::StagePayloadKind::Landform ? static_cast<const landform::Landform*>(payload) : nullptr;
    }
    void onStageBegin(std::string_view id, std::string_view parent, int sub,
                      profile::StagePayloadKind k, const void* p) noexcept override {
        if (observer && planet)
            observer->beforeNode(*planet, {id, parent, GeologyNodeKind::Process, true, true, 0, dtYears, sub, asLandform(k, p)});
    }
    void onStageEnd(std::string_view id, std::string_view parent, uint64_t us, int sub,
                    profile::StagePayloadKind k, const void* p) noexcept override {
        if (observer && planet)
            observer->afterNode(*planet, {id, parent, GeologyNodeKind::Process, true, true, us, dtYears, sub, asLandform(k, p)});
    }
};

// Surface-phase handlers (WetLand / WetOcean / Dry branches), defined in GeologicalStepSurface.cpp.
bool predWetLand(const StepExec& e) noexcept;
bool predWetLandEroded(const StepExec& e) noexcept;
bool predWetLandEquil(const StepExec& e) noexcept;
bool predWetOcean(const StepExec& e) noexcept;
bool predWetOceanEquil(const StepExec& e) noexcept;
bool predDry(const StepExec& e) noexcept;
bool predDryEquil(const StepExec& e) noexcept;
bool predDepositBlackShale(const StepExec& e) noexcept;

void execErodeSurface(StepExec& e);
void execErodeCoasts(StepExec& e);
void execAeolianWet(StepExec& e);
void execIsostasyPostErosion(StepExec& e);
void execCrustWaterWet(StepExec& e);
void execEquilibratePostErosion(StepExec& e);
void execClearDryRivers(StepExec& e);
void execCrustWaterOcean(StepExec& e);
void execEquilibratePostOceanHydration(StepExec& e);
void execDryDatum(StepExec& e);
void execAeolianDry(StepExec& e);
void execEquilibratePostDryAeolian(StepExec& e);
void execDepositBlackShale(StepExec& e);

} // namespace derivean::planet::detail
