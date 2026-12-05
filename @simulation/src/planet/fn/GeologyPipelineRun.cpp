#include "planet/fn/GeologyPipeline.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/TransactionalStep.hpp"

#include <algorithm>
#include <array>
#include <utility>

namespace derivean::planet {
namespace {

const char* kindLabel(GeologyNodeKind kind) noexcept {
    switch (kind) {
        case GeologyNodeKind::Process: return "Process";
        case GeologyNodeKind::Equilibration: return "Equilibration";
        case GeologyNodeKind::Boundary: return "Boundary";
    }
    return "Unknown";
}

} // namespace

std::string formatGeologyFields(GeologyField mask) {
    using F = GeologyField;
    static constexpr std::array<std::pair<GeologyField, const char*>, 20> Names{{
        {F::Mantle, "Mantle"}, {F::CrustLoad, "CrustLoad"}, {F::CrustThermal, "CrustThermal"},
        {F::CrustHydration, "CrustHydration"}, {F::Lid, "Lid"}, {F::Tectonics, "Tectonics"},
        {F::Elevation, "Elevation"}, {F::Ocean, "Ocean"}, {F::Hydrology, "Hydrology"}, {F::Ice, "Ice"},
        {F::Climate, "Climate"}, {F::Carbon, "Carbon"}, {F::Impacts, "Impacts"}, {F::Landform, "Landform"},
        {F::Fabric, "Fabric"}, {F::Events, "Events"}, {F::Ledger, "Ledger"}, {F::Rivers, "Rivers"},
        {F::StepScratch, "StepScratch"}, {F::Clock, "Clock"},
    }};
    std::string out;
    for (const auto& [flag, name] : Names) {
        if (!hasField(mask, flag)) continue;
        if (!out.empty()) out += ",";
        out += name;
    }
    return out.empty() ? "None" : out;
}

std::string formatGeologyPipeline(const CompiledGeologyPipeline& plan, bool mermaid) {
    std::string out;
    if (mermaid) {
        out += "flowchart TD\n";
        std::string_view curParent;
        for (size_t i = 0; i < plan.nodes.size(); ++i) {
            const auto& n = plan.nodes[i];
            if (n.parent != curParent) {
                if (!curParent.empty()) out += "  end\n";
                curParent = n.parent;
                out += "  subgraph " + std::string(curParent) + "\n";
            }
            const bool en = i < plan.enabled.size() && plan.enabled[i] != 0;
            out += "    n" + std::to_string(i) + "[\"" + std::string(n.id) + " (" + kindLabel(n.kind)
                + (en ? ")\"]\n" : ", DISABLED)\"]\n");
        }
        if (!curParent.empty()) out += "  end\n";
        for (size_t i = 0; i < plan.nodes.size(); ++i)
            for (std::string_view dep : plan.nodes[i].after)
                if (!dep.empty()) if (const int d = plan.indexOf(dep); d >= 0)
                    out += "  n" + std::to_string(d) + " --> n" + std::to_string(i) + "\n";
        return out;
    }
    for (size_t i = 0; i < plan.nodes.size(); ++i) {
        const auto& n = plan.nodes[i];
        const bool en = i < plan.enabled.size() && plan.enabled[i] != 0;
        out += std::to_string(i) + ". [" + std::string(n.parent) + "] " + std::string(n.id)
            + " (" + kindLabel(n.kind) + (en ? ")" : ", DISABLED)")
            + " R={" + formatGeologyFields(n.reads) + "} W={" + formatGeologyFields(n.writes) + "}\n";
    }
    return out;
}

GeologyStepStatus stepSingleGeologyWithPipeline(Planet& planet, double dtYears,
                                                const CompiledGeologyPipeline& pipeline,
                                                GeologyObserver* observer, core::Workers* workers,
                                                const std::atomic<bool>* cancel) {
    if (!pipeline.valid || !pipeline.canonical) {
        return {false, GeologyFailureReason::NonFiniteState, 0.0, dtYears, 0, 0.0, 0.0};
    }
    GeologicalStepBuffers buffers;
    const GeologyStepStatus st = commitTransactionalStep(planet, dtYears, workers, buffers, cancel, &pipeline, observer);
    if (st.committed) {
        planet.nextStepYears = 0.0;
        planet.pendingYears = 0.0;
        const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
        planet.mantle.dayHours = rot.dayHours;
        planet.mantle.omega = rot.omegaRadPerSec;
    }
    return st;
}

bool advanceGeologyWithPipeline(Planet& planet, double targetYears, const CompiledGeologyPipeline& pipeline,
                                GeologyObserver* observer, core::Workers* workers,
                                const std::atomic<bool>* cancel, double* committedYearsOut) {
    if (committedYearsOut) *committedYearsOut = 0.0;
    if (!pipeline.valid || !pipeline.canonical) return false;
    bool changed = false;
    GeologicalStepBuffers buffers;
    while (true) {
        if (cancel && cancel->load(std::memory_order_relaxed)) {
            planet.lastGeologyStatus = {false, GeologyFailureReason::Cancelled, 0.0, 0.0, 0, 0.0, 0.0};
            planet.pendingYears = 0.0;
            const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
            planet.mantle.dayHours = rot.dayHours;
            planet.mantle.omega = rot.omegaRadPerSec;
            return changed;
        }
        const double savedNext = planet.nextStepYears;
        const double nextYears = ensureNextGeologyStepYears(planet, targetYears, workers);
        if (nextYears <= 0.0 || planet.time + nextYears > targetYears) break;
        const GeologyStepStatus st = commitTransactionalStep(planet, nextYears, workers, buffers, cancel, &pipeline, observer);
        if (!st.committed) {
            planet.nextStepYears = savedNext;
            if (st.reason == GeologyFailureReason::Cancelled || changed) {
                if (st.reason == GeologyFailureReason::Cancelled) planet.pendingYears = 0.0;
                const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
                planet.mantle.dayHours = rot.dayHours;
                planet.mantle.omega = rot.omegaRadPerSec;
            }
            return changed;
        }
        planet.nextStepYears = 0.0;
        planet.pendingYears = 0.0;
        if (committedYearsOut) *committedYearsOut += st.committedDtYears;
        changed = true;
    }
    planet.pendingYears = std::max(0.0, targetYears - planet.time);
    const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
    planet.mantle.dayHours = rot.dayHours;
    planet.mantle.omega = rot.omegaRadPerSec;
    return changed;
}

} // namespace derivean::planet
