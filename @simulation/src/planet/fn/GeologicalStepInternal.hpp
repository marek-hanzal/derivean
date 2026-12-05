#pragma once

#include "planet/fn/GeologyPipeline.hpp"
#include "planet/fn/PlanetInternal.hpp"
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

enum class NodeIdx : size_t {
    RiversDrain = 0, MantleStep, HeatPipes, PlanetaryState, RescaleStokes, ClockAdvance,
    TectonicsStep, MeasureLid, PromoteMarine, EquilibratePostTectonics, MeanRain, GeothermPre,
    ErodeSurface, ErodeCoasts, AeolianWet, IsostasyPostErosion, CrustWaterWet, EquilibratePostErosion,
    ClearDryRivers, CrustWaterOcean, EquilibratePostOceanHydration, AeolianDry, EquilibratePostDryAeolian,
    CarbonStep, SnowballCap, ImpactsStep, EquilibratePostImpact, CarbonPostImpact,
    GeothermPost, PublishMarine, AdvanceLandform,
    Count,
};

inline constexpr std::array<std::string_view, size_t(NodeIdx::Count)> ExpectedNodeIds{{
    "rivers.drain", "mantle.step", "magmatism.heatPipes", "state.planetary", "mantle.rescaleStokes", "clock.advance",
    "tectonics.step", "tectonics.measureLid", "ocean.promoteMarine", "equilibrate.postTectonics", "climate.meanRain", "tectonics.geothermPre",
    "hydrology.erodeSurface", "coast.erodeCoasts", "aeolian.transportWet", "isostasy.postErosion", "tectonics.crustWaterWet", "equilibrate.postErosion",
    "hydrology.clearDryRivers", "tectonics.crustWaterOcean", "equilibrate.postOceanHydration", "aeolian.transportDry", "equilibrate.postDryAeolian",
    "carbon.step", "carbon.snowballCap", "impacts.step", "equilibrate.postImpact", "carbon.postImpact",
    "tectonics.geothermPost", "ocean.publishMarine", "landform.advance",
}};

inline bool verifyNodeIdxAlignment(const CompiledGeologyPipeline& plan) noexcept {
    if (plan.nodes.size() != ExpectedNodeIds.size()) return false;
    for (size_t i = 0; i < ExpectedNodeIds.size(); ++i)
        if (plan.nodes[i].id != ExpectedNodeIds[i]) return false;
    return true;
}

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
    bool eroded{false};
    bool impacted{false};
    bool postGeomChanged{false};
};

struct StepRunner {
    Planet& planet;
    double dtYears{};
    core::Workers* workers{nullptr};
    profile::StepProfile* prof{nullptr};
    const CompiledGeologyPipeline& plan;
    GeologyObserver* observer{nullptr};
    GeologicalStepAttempt& attempt;

    template <typename Fn>
    void run(NodeIdx id, bool cond, Fn&& fn) const {
        const size_t idx = size_t(id);
        const bool active = idx < plan.enabled.size() && plan.enabled[idx] != 0 && cond;
        if (!observer) {
            if (active) fn();
            return;
        }
        const GeologyNodeSpec& spec = plan.nodes[idx];
        GeologyNodeEvent ev{spec.id, spec.parent, spec.kind, false, active, 0, dtYears, -1};
        observer->beforeNode(planet, ev);
        const auto t0 = std::chrono::steady_clock::now();
        struct NodeScopeGuard {
            GeologyObserver* obs;
            const Planet& p;
            GeologyNodeEvent& e;
            std::chrono::steady_clock::time_point start;
            bool timed;
            ~NodeScopeGuard() {
                if (timed) {
                    const auto us = std::chrono::duration_cast<std::chrono::microseconds>(
                        std::chrono::steady_clock::now() - start).count();
                    e.elapsedUs = uint64_t(us > 0 ? us : 0);
                }
                obs->afterNode(p, e);
            }
        } guard{observer, planet, ev, t0, active};
        if (active) fn();
    }

    void settleWater(bool fastDrawdown) const {
        settlePlanetStandingWater(planet, prof, workers, fastDrawdown);
    }

    bool checkFlex(const isostasy::FlexureSolveStatus& st) const {
        if (!std::isfinite(st.relativeResidual) || st.relativeResidual > attempt.flexureResidual)
            attempt.flexureResidual = st.relativeResidual;
        if (!st.converged) {
            attempt.ok = false;
            attempt.reason = GeologyFailureReason::FlexureDidNotConverge;
            return false;
        }
        return true;
    }
};

void runGeologicalSurfacePhase(const StepRunner& runner, GeologyStepContext& ctx,
                               std::vector<tectonics::SurfaceExchange>& stepRiverExchange,
                               std::vector<tectonics::SurfaceExchange>& stepWindExchange);

} // namespace derivean::planet::detail
