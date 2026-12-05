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

constexpr std::array<GeologyNodeSpec, 34> CanonicalNodes{{
    {"rivers.drain", "tectonics_phase", K::Boundary, B::Always, F::Rivers | F::Ocean | F::Hydrology, F::Rivers | F::Ocean | F::Hydrology, {}, false, false},
    {"mantle.step", "tectonics_phase", K::Process, B::Always, F::Mantle | F::CrustLoad | F::Lid | F::Tectonics | F::Climate, F::Mantle | F::StepScratch, {"rivers.drain"}, false, false},
    {"magmatism.heatPipes", "tectonics_phase", K::Process, B::Always, F::Mantle | F::CrustLoad | F::Ocean | F::Climate, F::Mantle | F::CrustLoad | F::Events | F::Ledger | F::StepScratch, {"mantle.step"}, false, false},
    {"state.planetary", "tectonics_phase", K::Boundary, B::Always, F::Mantle | F::CrustLoad | F::Lid | F::Ocean | F::Hydrology | F::Ice | F::Climate | F::Carbon | F::Ledger, F::Mantle | F::CrustLoad | F::Ocean | F::Ice | F::Climate | F::Carbon | F::Ledger | F::StepScratch, {"magmatism.heatPipes"}, false, true},
    {"mantle.rescaleStokes", "tectonics_phase", K::Boundary, B::Always, F::Mantle | F::Climate, F::Mantle, {"state.planetary"}, false, false},
    {"clock.advance", "tectonics_phase", K::Boundary, B::Always, F::Clock, F::Clock, {"mantle.rescaleStokes"}, false, false},
    {"tectonics.step", "tectonics_phase", K::Process, B::Always, F::Mantle | F::CrustLoad | F::Lid | F::Tectonics | F::Elevation | F::Ocean | F::Hydrology | F::Climate | F::Fabric | F::StepScratch, F::CrustLoad | F::Lid | F::Tectonics | F::Ocean | F::Hydrology | F::Fabric | F::Events | F::Ledger | F::StepScratch, {"clock.advance"}, false, true},
    {"tectonics.measureLid", "tectonics_phase", K::Boundary, B::Always, F::Lid, F::Lid, {"tectonics.step"}, false, false},
    {"ocean.promoteMarine", "tectonics_phase", K::Boundary, B::Always, F::Ocean | F::Hydrology | F::Ledger, F::Ocean | F::Hydrology, {"tectonics.measureLid"}, false, true},
    {"equilibrate.postTectonics", "tectonics_phase", K::Equilibration, B::Always, F::CrustLoad | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"ocean.promoteMarine"}, true, false},
    {"climate.meanRain", "tectonics_phase", K::Boundary, B::Always, F::Elevation | F::Ocean | F::Ice | F::Climate, F::Climate, {"equilibrate.postTectonics"}, false, false},
    {"tectonics.geothermPre", "tectonics_phase", K::Boundary, B::Always, F::CrustLoad | F::Lid | F::Mantle | F::Climate | F::Elevation | F::Ocean | F::Hydrology | F::Ledger, F::CrustThermal | F::Hydrology | F::StepScratch, {"climate.meanRain"}, false, false},
    {"hydrology.erodeSurface", "surface_wet_land", K::Process, B::WetLand, F::Elevation | F::CrustLoad | F::Ocean | F::Hydrology | F::Climate | F::Ice | F::Fabric, F::CrustLoad | F::Hydrology | F::Fabric | F::Ledger | F::StepScratch, {"tectonics.geothermPre"}, false, false},
    {"coast.erodeCoasts", "surface_wet_land", K::Process, B::WetLand, F::Elevation | F::CrustLoad | F::Ocean | F::Hydrology | F::Tectonics | F::Climate | F::Mantle | F::Fabric, F::CrustLoad | F::Hydrology | F::Fabric | F::Ledger, {"hydrology.erodeSurface"}, false, true},
    {"aeolian.transportWet", "surface_wet_land", K::Process, B::WetLand, F::Elevation | F::CrustLoad | F::Ocean | F::Climate | F::Fabric, F::CrustLoad | F::Hydrology | F::Fabric | F::Ledger | F::StepScratch, {"coast.erodeCoasts"}, false, true},
    {"isostasy.postErosion", "surface_wet_land", K::Equilibration, B::WetLand, F::CrustLoad | F::Ice | F::Mantle | F::Ocean, F::Elevation, {"aeolian.transportWet"}, true, false},
    {"tectonics.crustWaterWet", "surface_wet_land", K::Process, B::WetLand, F::CrustLoad | F::Ocean | F::Elevation | F::Ledger, F::CrustHydration | F::Ocean | F::Ledger, {"isostasy.postErosion"}, false, true},
    {"equilibrate.postErosion", "surface_wet_land", K::Equilibration, B::WetLand, F::CrustLoad | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"tectonics.crustWaterWet"}, true, false},
    {"hydrology.clearDryRivers", "surface_wet_ocean", K::Boundary, B::WetOcean, F::Hydrology, F::Hydrology, {"tectonics.geothermPre"}, false, false},
    {"tectonics.crustWaterOcean", "surface_wet_ocean", K::Process, B::WetOcean, F::CrustLoad | F::Ocean | F::Elevation | F::Ledger, F::CrustHydration | F::Ocean | F::Ledger, {"hydrology.clearDryRivers"}, false, false},
    {"equilibrate.postOceanHydration", "surface_wet_ocean", K::Equilibration, B::WetOcean, F::CrustLoad | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"tectonics.crustWaterOcean"}, true, false},
    {"climate.dryDatum", "surface_dry", K::Boundary, B::Dry, F::Elevation | F::Climate, F::Hydrology | F::Climate, {"tectonics.geothermPre"}, false, false},
    {"aeolian.transportDry", "surface_dry", K::Process, B::Dry, F::Elevation | F::CrustLoad | F::Climate | F::Fabric, F::CrustLoad | F::Hydrology | F::Fabric | F::Ledger | F::StepScratch, {"climate.dryDatum"}, false, false},
    {"equilibrate.postDryAeolian", "surface_dry", K::Equilibration, B::Dry, F::CrustLoad | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"aeolian.transportDry"}, true, false},
    {"carbon.step", "carbon_impacts", K::Boundary, B::Always, F::CrustLoad | F::Ocean | F::Climate | F::Carbon | F::Ice | F::StepScratch | F::Ledger, F::Carbon | F::Climate | F::CrustThermal | F::Ledger | F::StepScratch, {"equilibrate.postErosion", "equilibrate.postOceanHydration", "equilibrate.postDryAeolian"}, false, false},
    {"carbon.snowballCap", "carbon_impacts", K::Boundary, B::PostSnowballCap, F::CrustLoad | F::Elevation | F::Ocean | F::Ice | F::Fabric | F::Climate | F::StepScratch, F::CrustLoad | F::Fabric | F::Ledger, {"carbon.step"}, false, false},
    {"equilibrate.postSnowballCap", "carbon_impacts", K::Equilibration, B::PostSnowballCap, F::CrustLoad | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"carbon.snowballCap"}, true, false},
    {"impacts.step", "carbon_impacts", K::Process, B::Always, F::Impacts | F::CrustLoad | F::Elevation | F::Ocean | F::Clock, F::Impacts | F::CrustLoad | F::Ocean | F::Events | F::Ledger | F::StepScratch, {"carbon.step", "equilibrate.postSnowballCap"}, false, false},
    {"equilibrate.postImpact", "carbon_impacts", K::Equilibration, B::PostImpact, F::CrustLoad | F::Ice | F::Mantle | F::Ocean | F::Hydrology | F::Ledger, F::Elevation | F::Ocean | F::Hydrology, {"impacts.step"}, true, false},
    {"carbon.postImpact", "carbon_impacts", K::Boundary, B::PostImpact, F::CrustLoad | F::Ocean | F::Climate | F::Carbon, F::Carbon | F::Climate | F::Ledger, {"equilibrate.postImpact"}, false, false},
    {"tectonics.geothermPost", "publish", K::Boundary, B::Always, F::CrustLoad | F::Lid | F::Mantle | F::Climate, F::CrustThermal, {"carbon.postImpact"}, false, false},
    {"ocean.publishMarine", "publish", K::Boundary, B::Always, F::Ocean | F::Elevation, F::Ocean, {"tectonics.geothermPost"}, false, false},
    {"ocean.depositBlackShale", "publish", K::Process, B::Always, F::Elevation | F::Ocean | F::Hydrology | F::Ice | F::Climate | F::Carbon | F::CrustLoad | F::Ledger | F::Clock, F::Ocean, {"ocean.publishMarine"}, false, false},
    {"landform.advance", "publish", K::Process, B::Always, F::CrustLoad | F::Lid | F::Elevation | F::Ocean | F::Hydrology | F::Climate | F::Landform, F::Landform | F::Hydrology, {"ocean.publishMarine"}, false, false},
}};

std::vector<std::string_view> expandDisableAlias(std::string_view token) {
    if (token == "aeolian" || token == "wind") return {"aeolian.transportWet", "aeolian.transportDry"};
    if (token == "crustWater" || token == "hydration") return {"tectonics.crustWaterWet", "tectonics.crustWaterOcean"};
    if (token == "fluvial" || token == "rivers") return {"hydrology.erodeSurface"};
    if (token == "coast" || token == "coasts") return {"coast.erodeCoasts"};
    if (token == "impacts") return {"impacts.step"};
    if (token == "blackShale" || token == "anoxia") return {"ocean.depositBlackShale"};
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

bool verifyPathContracts(std::span<const GeologyNodeSpec> specs, const std::vector<uint8_t>& enabled,
                         GeologyBranch surfBranch, bool withSnowballCap, bool withImpact, std::string& errorOut) {
    bool elevDirty = false, oceanDirty = false;
    std::string_view elevDirtyParent, oceanDirtyParent, elevWriter, oceanWriter;
    for (size_t i = 0; i < specs.size(); ++i) {
        if (!enabled[i]) continue;
        const auto& n = specs[i];
        const bool activeOnPath = (n.branch == B::Always) || (n.branch == surfBranch)
                               || (withSnowballCap && n.branch == B::PostSnowballCap)
                               || (withImpact && n.branch == B::PostImpact);
        if (!activeOnPath) continue;

        if (n.kind != K::Equilibration) {
            const bool elevIntraOk = n.intraPhaseStaleOk && !elevDirtyParent.empty() && n.parent == elevDirtyParent;
            const bool oceanIntraOk = n.intraPhaseStaleOk && !oceanDirtyParent.empty() && n.parent == oceanDirtyParent;
            if (elevDirty && !elevIntraOk && hasField(n.reads, F::Elevation)) {
                errorOut = "contract violation: '" + std::string(n.id) + "' reads stale Elevation after '" + std::string(elevWriter) + "'";
                return false;
            }
            if (oceanDirty && !oceanIntraOk && hasField(n.reads, F::Ocean)) {
                errorOut = "contract violation: '" + std::string(n.id) + "' reads stale Ocean after '" + std::string(oceanWriter) + "'";
                return false;
            }
        }
        if (n.clearsEquilibrationDirty) {
            if (hasField(n.writes, F::Elevation)) { elevDirty = false; elevDirtyParent = {}; elevWriter = {}; }
            if (hasField(n.writes, F::Ocean)) { oceanDirty = false; oceanDirtyParent = {}; oceanWriter = {}; }
        } else {
            const bool skipNoImpactWrite = (!withImpact && n.id == "impacts.step");
            if (!skipNoImpactWrite && hasField(n.writes, F::CrustLoad)) {
                elevDirty = true; oceanDirty = true;
                elevDirtyParent = n.parent; oceanDirtyParent = n.parent;
                elevWriter = n.id; oceanWriter = n.id;
            }
            if (!skipNoImpactWrite && hasField(n.writes, F::CrustHydration)) {
                oceanDirty = true; oceanDirtyParent = n.parent; oceanWriter = n.id;
            }
        }
    }
    if (elevDirty || oceanDirty) {
        errorOut = "contract violation: path ended with unequilibrated " + std::string(elevDirty ? "Elevation" : "Ocean")
                 + " after '" + std::string(elevDirty ? elevWriter : oceanWriter) + "'";
        return false;
    }
    return true;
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
        if (specs[i].clearsEquilibrationDirty && specs[i].kind != K::Equilibration) {
            out.error = "non-Equilibration node '" + std::string(specs[i].id) + "' cannot clear equilibration dirty state";
            return out;
        }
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

    // Verify reads/writes & equilibration contracts across all 12 concrete execution paths
    // ({WetLand, WetOcean, Dry} x {NoSnowballCap, WithSnowballCap} x {NoImpact, WithImpact}).
    for (GeologyBranch sb : {B::WetLand, B::WetOcean, B::Dry}) {
        for (bool withSnowballCap : {false, true}) {
            for (bool withImpact : {false, true}) {
                if (!verifyPathContracts(specs, out.enabled, sb, withSnowballCap, withImpact, out.error)) return out;
            }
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
    assert(DefaultPlan.valid && DefaultPlan.canonical);
    return DefaultPlan;
}

} // namespace derivean::planet
