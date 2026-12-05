#include "planet/fn/GeologyPipeline.hpp"

#include <array>
#include <cassert>
#include <string_view>
#include <unordered_map>

namespace derivean::planet {
namespace {

using F = GeologyField;
using K = GeologyNodeKind;
using B = GeologyBranch;

constexpr std::array<GeologyNodeSpec, 31> CanonicalNodes{{
    {"rivers.drain", "deep_earth", K::Boundary, B::Always, F::Rivers | F::Ocean | F::Hydrology, F::Rivers | F::Ocean | F::Hydrology, {}, false, false, false},
    {"mantle.step", "deep_earth", K::Process, B::Always, F::Mantle | F::Crust | F::Lid | F::Tectonics | F::Climate, F::Mantle | F::StepScratch, {"rivers.drain"}, false, false, false},
    {"magmatism.heatPipes", "deep_earth", K::Process, B::Always, F::Mantle | F::Crust | F::Ocean | F::Climate, F::Mantle | F::Crust | F::Events | F::Ledger | F::StepScratch, {"mantle.step"}, true, false, false},
    {"state.planetary", "deep_earth", K::Boundary, B::Always, F::Mantle | F::Crust | F::Lid | F::Ocean | F::Hydrology | F::Ice | F::Climate | F::Carbon | F::Ledger, F::Mantle | F::Ocean | F::Ice | F::Climate | F::Carbon | F::Ledger | F::StepScratch, {"magmatism.heatPipes"}, true, false, false},
    {"mantle.rescaleStokes", "deep_earth", K::Boundary, B::Always, F::Mantle | F::Climate, F::Mantle, {"state.planetary"}, false, false, false},
    {"clock.advance", "deep_earth", K::Boundary, B::Always, F::Clock, F::Clock, {"mantle.rescaleStokes"}, false, false, false},
    {"tectonics.step", "tectonics_phase", K::Process, B::Always, F::Mantle | F::Crust | F::Lid | F::Tectonics | F::Elevation | F::Ocean | F::Hydrology | F::Climate | F::Fabric | F::StepScratch, F::Crust | F::Lid | F::Tectonics | F::Ocean | F::Hydrology | F::Fabric | F::Events | F::Ledger | F::StepScratch, {"clock.advance"}, true, false, false},
    {"tectonics.measureLid", "tectonics_phase", K::Boundary, B::Always, F::Lid, F::Lid, {"tectonics.step"}, false, false, false},
    {"ocean.promoteMarine", "tectonics_phase", K::Boundary, B::Always, F::Ocean | F::Hydrology | F::Ledger, F::Ocean | F::Hydrology, {"tectonics.measureLid"}, false, false, false},
    {"equilibrate.postTectonics", "tectonics_phase", K::Equilibration, B::Always, F::Crust | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"ocean.promoteMarine"}, false, true, false},
    {"climate.meanRain", "tectonics_phase", K::Boundary, B::Always, F::Elevation | F::Ocean | F::Ice | F::Climate, F::Climate, {"equilibrate.postTectonics"}, false, false, true},
    {"tectonics.geothermPre", "tectonics_phase", K::Boundary, B::Always, F::Crust | F::Lid | F::Mantle | F::Climate, F::Crust, {"climate.meanRain"}, false, false, false},
    {"hydrology.erodeSurface", "surface_wet_land", K::Process, B::WetLand, F::Elevation | F::Crust | F::Ocean | F::Hydrology | F::Climate | F::Ice | F::Fabric, F::Crust | F::Hydrology | F::Fabric | F::Ledger | F::StepScratch, {"tectonics.geothermPre"}, true, false, true},
    {"coast.erodeCoasts", "surface_wet_land", K::Process, B::WetLand, F::Elevation | F::Crust | F::Ocean | F::Hydrology | F::Tectonics | F::Climate | F::Mantle | F::Fabric, F::Crust | F::Hydrology | F::Fabric | F::Ledger, {"hydrology.erodeSurface"}, true, false, false},
    {"aeolian.transportWet", "surface_wet_land", K::Process, B::WetLand, F::Elevation | F::Crust | F::Ocean | F::Climate | F::Fabric, F::Crust | F::Hydrology | F::Fabric | F::Ledger | F::StepScratch, {"coast.erodeCoasts"}, true, false, false},
    {"isostasy.postErosion", "surface_wet_land", K::Equilibration, B::WetLand, F::Crust | F::Ice | F::Mantle | F::Ocean, F::Elevation, {"aeolian.transportWet"}, false, false, false},
    {"tectonics.crustWaterWet", "surface_wet_land", K::Process, B::WetLand, F::Crust | F::Ocean | F::Elevation | F::Ledger, F::Crust | F::Ocean | F::Ledger, {"isostasy.postErosion"}, false, false, false},
    {"equilibrate.postErosion", "surface_wet_land", K::Equilibration, B::WetLand, F::Crust | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"tectonics.crustWaterWet"}, false, true, false},
    {"hydrology.clearDryRivers", "surface_wet_ocean", K::Boundary, B::WetOcean, F::Hydrology, F::Hydrology, {"tectonics.geothermPre"}, false, false, false},
    {"tectonics.crustWaterOcean", "surface_wet_ocean", K::Process, B::WetOcean, F::Crust | F::Ocean | F::Elevation | F::Ledger, F::Crust | F::Ocean | F::Ledger, {"hydrology.clearDryRivers"}, false, false, false},
    {"equilibrate.postOceanHydration", "surface_wet_ocean", K::Equilibration, B::WetOcean, F::Crust | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"tectonics.crustWaterOcean"}, false, true, false},
    {"aeolian.transportDry", "surface_dry", K::Process, B::Dry, F::Elevation | F::Crust | F::Climate | F::Fabric, F::Crust | F::Hydrology | F::Climate | F::Fabric | F::Ledger | F::StepScratch, {"tectonics.geothermPre"}, true, false, true},
    {"equilibrate.postDryAeolian", "surface_dry", K::Equilibration, B::Dry, F::Crust | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"aeolian.transportDry"}, false, true, false},
    {"carbon.step", "carbon_impacts", K::Boundary, B::Always, F::Crust | F::Ocean | F::Climate | F::Carbon | F::Ice | F::StepScratch | F::Ledger, F::Carbon | F::Climate | F::Crust | F::Ledger | F::StepScratch, {"equilibrate.postErosion", "equilibrate.postOceanHydration", "equilibrate.postDryAeolian"}, false, false, true},
    {"carbon.snowballCap", "carbon_impacts", K::Boundary, B::Always, F::Crust | F::Fabric | F::StepScratch, F::Crust | F::Fabric | F::Ledger, {"carbon.step"}, false, false, false},
    {"impacts.step", "carbon_impacts", K::Process, B::Always, F::Impacts | F::Crust | F::Elevation | F::Ocean | F::Clock, F::Impacts | F::Crust | F::Ocean | F::Events | F::Ledger | F::StepScratch, {"carbon.snowballCap"}, true, false, false},
    {"equilibrate.postImpact", "carbon_impacts", K::Equilibration, B::PostImpact, F::Crust | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"impacts.step"}, false, true, false},
    {"carbon.postImpact", "carbon_impacts", K::Boundary, B::PostImpact, F::Crust | F::Ocean | F::Climate | F::Carbon, F::Carbon | F::Climate | F::Ledger, {"equilibrate.postImpact"}, false, false, true},
    {"tectonics.geothermPost", "publish", K::Boundary, B::Always, F::Crust | F::Lid | F::Mantle | F::Climate, F::Crust, {"carbon.postImpact"}, false, false, false},
    {"ocean.publishMarine", "publish", K::Boundary, B::Always, F::Ocean | F::Elevation, F::Ocean, {"tectonics.geothermPost"}, false, false, true},
    {"landform.advance", "publish", K::Process, B::Always, F::Crust | F::Lid | F::Elevation | F::Ocean | F::Hydrology | F::Climate | F::Landform, F::Landform | F::Hydrology, {"ocean.publishMarine"}, false, false, true},
}};

std::vector<std::string_view> expandDisableAlias(std::string_view token) {
    if (token == "aeolian" || token == "wind") return {"aeolian.transportWet", "aeolian.transportDry"};
    if (token == "crustWater" || token == "hydration") return {"tectonics.crustWaterWet", "tectonics.crustWaterOcean"};
    if (token == "fluvial" || token == "rivers") return {"hydrology.erodeSurface"};
    if (token == "coast" || token == "coasts") return {"coast.erodeCoasts"};
    if (token == "impacts") return {"impacts.step"};
    if (token == "landform") return {"landform.advance"};
    if (token == "tectonics") return {"tectonics.step"};
    if (token == "mantle") return {"mantle.step"};
    if (token == "magmatism" || token == "heatPipes") return {"magmatism.heatPipes"};
    return {token};
}

bool hasCycleDfs(size_t u, const std::vector<std::vector<size_t>>& edges, std::vector<uint8_t>& color) {
    color[u] = 1;
    for (size_t v : edges[u]) {
        if (color[v] == 1) return true;
        if (color[v] == 0 && hasCycleDfs(v, edges, color)) return true;
    }
    color[u] = 2;
    return false;
}

const char* kindName(GeologyNodeKind kind) noexcept {
    switch (kind) {
        case K::Process: return "Process";
        case K::Equilibration: return "Equilibration";
        case K::Boundary: return "Boundary";
    }
    return "Unknown";
}

} // namespace

std::span<const GeologyNodeSpec> canonicalGeologyNodes() noexcept { return CanonicalNodes; }

CompiledGeologyPipeline validateGeologyPipeline(std::span<const GeologyNodeSpec> specs,
                                                const GeologyPipelineConfig& config) {
    CompiledGeologyPipeline out;
    out.nodes.assign(specs.begin(), specs.end());
    out.enabled.assign(specs.size(), 1u);

    std::unordered_map<std::string_view, size_t> indexById;
    indexById.reserve(specs.size());
    for (size_t i = 0; i < specs.size(); ++i) {
        if (specs[i].id.empty()) { out.error = "empty node id"; return out; }
        if (!indexById.emplace(specs[i].id, i).second) { out.error = "duplicate node id: " + std::string(specs[i].id); return out; }
    }

    std::vector<std::vector<size_t>> adj(specs.size());
    for (size_t i = 0; i < specs.size(); ++i) {
        for (std::string_view dep : specs[i].after) {
            if (dep.empty()) continue;
            const auto it = indexById.find(dep);
            if (it == indexById.end()) {
                out.error = "node '" + std::string(specs[i].id) + "' depends on unknown node '" + std::string(dep) + "'";
                return out;
            }
            adj[it->second].push_back(i);
        }
    }
    std::vector<uint8_t> color(specs.size(), 0);
    for (size_t i = 0; i < specs.size(); ++i)
        if (color[i] == 0 && hasCycleDfs(i, adj, color)) { out.error = "cycle detected in geology pipeline dependencies"; return out; }
    for (size_t i = 0; i < specs.size(); ++i) {
        for (std::string_view dep : specs[i].after) {
            if (!dep.empty() && indexById[dep] >= i) {
                out.error = "order violation: '" + std::string(specs[i].id) + "' precedes dependency '" + std::string(dep) + "'";
                return out;
            }
        }
    }

    for (const std::string& raw : config.disabledProcesses) {
        if (raw.empty()) continue;
        for (std::string_view target : expandDisableAlias(raw)) {
            const auto it = indexById.find(target);
            if (it == indexById.end()) { out.error = "unknown process node in disable list: '" + raw + "'"; return out; }
            if (specs[it->second].kind != K::Process) {
                out.error = "cannot disable non-Process node '" + std::string(target) + "' (" + kindName(specs[it->second].kind) + ")";
                return out;
            }
            out.enabled[it->second] = 0u;
        }
    }

    std::array<bool, 5> dirtyByBranch{};
    std::array<std::string_view, 5> dirtyWriter{};
    for (size_t i = 0; i < specs.size(); ++i) {
        if (!out.enabled[i]) continue;
        const auto& n = specs[i];
        const size_t b = size_t(n.branch);
        if (b >= dirtyByBranch.size()) { out.error = "invalid branch scope on node '" + std::string(n.id) + "'"; return out; }
        if (n.requiresEquilibratedElevation) {
            const bool dirty = (n.branch == B::Always)
                ? (dirtyByBranch[0] || dirtyByBranch[1] || dirtyByBranch[2] || dirtyByBranch[3] || dirtyByBranch[4])
                : (dirtyByBranch[0] || dirtyByBranch[b]);
            if (dirty) {
                std::string_view w = dirtyWriter[b];
                if (w.empty()) for (std::string_view candidate : dirtyWriter) if (!candidate.empty()) { w = candidate; break; }
                out.error = "equilibration invariant violation: '" + std::string(n.id)
                          + "' reads Elevation after crust/load mutation by '" + std::string(w) + "' without Equilibration";
                return out;
            }
        }
        if (n.clearsEquilibrationDirty) {
            if (n.branch == B::Always) { dirtyByBranch.fill(false); dirtyWriter.fill({}); }
            else if (n.branch == B::PostImpact) {
                dirtyByBranch[0] = false; dirtyWriter[0] = {};
                dirtyByBranch[b] = false; dirtyWriter[b] = {};
            } else { dirtyByBranch[b] = false; dirtyWriter[b] = {}; }
        } else if (n.marksElevationDirty) {
            dirtyByBranch[b] = true; dirtyWriter[b] = n.id;
        }
    }
    out.canonical = specs.size() == CanonicalNodes.size();
    for (size_t i = 0; out.canonical && i < specs.size(); ++i)
        if (specs[i].id != CanonicalNodes[i].id) out.canonical = false;
    out.valid = true;
    return out;
}

CompiledGeologyPipeline compileGeologyPipeline(const GeologyPipelineConfig& config) {
    return validateGeologyPipeline(canonicalGeologyNodes(), config);
}

const CompiledGeologyPipeline& defaultGeologyPipeline() noexcept {
    static const CompiledGeologyPipeline DefaultPlan = compileGeologyPipeline({});
    assert(DefaultPlan.valid);
    return DefaultPlan;
}

} // namespace derivean::planet
