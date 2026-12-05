#include "geomorphology/fn/CascadePipeline.hpp"

#include <array>
#include <cassert>
#include <sstream>
#include <unordered_map>

namespace derivean::geomorphology {
namespace {

using F = CascadeField;
using K = CascadeNodeKind;

constexpr F ConservedFields = F::Elevation | F::Bedrock | F::Sediment | F::Water
                            | F::Ice | F::RiverDischarge | F::Lithology;

constexpr std::array<CascadeNodeSpec, 9> CanonicalNodes{{
    {"boundary.sampleParent", "boundary", K::Boundary, F::None, ConservedFields, {}, false, false},
    {"boundary.computeInitialSlope", "boundary", K::Boundary, F::Elevation, F::Slope, {"boundary.sampleParent"}, false, false},
    {"process.relief", "refinement", K::Process, F::Elevation | F::Bedrock | F::Sediment | F::Lithology | F::Slope, F::Elevation | F::Bedrock | F::Sediment, {"boundary.computeInitialSlope"}, false, false},
    {"process.fluvial", "refinement", K::Process, F::Elevation | F::Bedrock | F::Sediment | F::Water | F::RiverDischarge | F::Slope, F::Elevation | F::Sediment | F::Water | F::RiverDischarge, {"process.relief"}, false, true},
    {"process.glacial", "refinement", K::Process, F::Elevation | F::Bedrock | F::Sediment | F::Ice | F::Slope, F::Elevation | F::Ice | F::Sediment, {"process.fluvial"}, false, true},
    {"process.coastal", "refinement", K::Process, F::Elevation | F::Sediment | F::Water | F::Slope, F::Elevation | F::Sediment | F::Water, {"process.glacial"}, false, true},
    {"process.volcanic", "refinement", K::Process, F::Elevation | F::Bedrock | F::Lithology | F::Slope, F::Elevation | F::Bedrock | F::Lithology, {"process.coastal"}, false, true},
    {"equilibrate.conserve", "equilibration", K::Equilibration, ConservedFields, ConservedFields, {"process.volcanic"}, true, false},
    {"equilibrate.slope", "equilibration", K::Equilibration, F::Elevation, F::Slope, {"equilibrate.conserve"}, false, false},
}};

std::string_view expandDisableAlias(std::string_view token) noexcept {
    if (token == "relief") return "process.relief";
    if (token == "fluvial" || token == "rivers") return "process.fluvial";
    if (token == "glacial" || token == "ice") return "process.glacial";
    if (token == "coastal" || token == "coast") return "process.coastal";
    if (token == "volcanic" || token == "volcanism") return "process.volcanic";
    return token;
}

bool hasCycleDfs(size_t u, const std::vector<std::vector<size_t>>& adj, std::vector<uint8_t>& color) {
    color[u] = 1u;
    for (size_t v : adj[u]) {
        if (color[v] == 1u) return true;
        if (color[v] == 0u && hasCycleDfs(v, adj, color)) return true;
    }
    color[u] = 2u;
    return false;
}

const char* kindName(CascadeNodeKind kind) noexcept {
    switch (kind) {
        case K::Process: return "Process";
        case K::Equilibration: return "Equilibration";
        case K::Boundary: return "Boundary";
    }
    return "Unknown";
}

bool verifyConservationContract(std::span<const CascadeNodeSpec> specs,
                                const std::vector<uint8_t>& enabled,
                                std::string& errorOut) {
    bool dirty = false;
    std::string_view dirtyPhase{};
    std::string_view dirtyWriter{};
    for (size_t i = 0; i < specs.size(); ++i) {
        if (enabled[i] == 0u) continue;
        const auto& n = specs[i];
        if (n.kind != K::Equilibration && dirty) {
            const bool intraOk = n.intraPhaseStaleOk && !dirtyPhase.empty() && n.phase == dirtyPhase;
            if (!intraOk && (static_cast<uint32_t>(n.reads & ConservedFields) != 0u)) {
                errorOut = "contract violation: '" + std::string(n.id)
                         + "' reads unconserved field after '" + std::string(dirtyWriter) + "'";
                return false;
            }
        }
        if (n.clearsConservationDirty) {
            dirty = false;
            dirtyPhase = {};
            dirtyWriter = {};
        } else if (n.kind == K::Process && (static_cast<uint32_t>(n.writes & ConservedFields) != 0u)) {
            dirty = true;
            dirtyPhase = n.phase;
            dirtyWriter = n.id;
        }
    }
    if (dirty) {
        errorOut = "contract violation: cascade pipeline ended with unconserved writes after '"
                 + std::string(dirtyWriter) + "'";
        return false;
    }
    return true;
}

} // namespace

std::span<const CascadeNodeSpec> canonicalCascadeNodes() noexcept { return CanonicalNodes; }

CompiledCascadePipeline validateCascadePipeline(std::span<const CascadeNodeSpec> specs,
                                                const CascadePipelineConfig& config) {
    CompiledCascadePipeline out;
    out.nodes.assign(specs.begin(), specs.end());
    out.enabled.assign(specs.size(), 1u);

    std::unordered_map<std::string_view, size_t> indexById;
    indexById.reserve(specs.size());
    for (size_t i = 0; i < specs.size(); ++i) {
        if (specs[i].id.empty()) {
            out.error = "empty node id";
            return out;
        }
        if (!indexById.emplace(specs[i].id, i).second) {
            out.error = "duplicate node id: " + std::string(specs[i].id);
            return out;
        }
        if (specs[i].clearsConservationDirty && specs[i].kind != K::Equilibration) {
            out.error = "non-Equilibration node '" + std::string(specs[i].id)
                      + "' cannot clear conservation dirty state";
            return out;
        }
    }

    std::vector<std::vector<size_t>> adj(specs.size());
    for (size_t i = 0; i < specs.size(); ++i) {
        for (std::string_view dep : specs[i].after) {
            if (dep.empty()) continue;
            const auto it = indexById.find(dep);
            if (it == indexById.end()) {
                out.error = "node '" + std::string(specs[i].id)
                          + "' depends on unknown node '" + std::string(dep) + "'";
                return out;
            }
            adj[it->second].push_back(i);
        }
    }

    std::vector<uint8_t> color(specs.size(), 0u);
    for (size_t i = 0; i < specs.size(); ++i) {
        if (color[i] == 0u && hasCycleDfs(i, adj, color)) {
            out.error = "cycle detected in cascade pipeline dependencies";
            return out;
        }
    }
    for (size_t i = 0; i < specs.size(); ++i) {
        for (std::string_view dep : specs[i].after) {
            if (!dep.empty() && indexById[dep] >= i) {
                out.error = "order violation: '" + std::string(specs[i].id)
                          + "' precedes dependency '" + std::string(dep) + "'";
                return out;
            }
        }
    }

    for (const std::string& raw : config.disabledProcesses) {
        if (raw.empty()) continue;
        const std::string_view target = expandDisableAlias(raw);
        const auto it = indexById.find(target);
        if (it == indexById.end()) {
            out.error = "unknown process node in disable list: '" + raw + "'";
            return out;
        }
        if (specs[it->second].kind != K::Process) {
            out.error = "cannot disable non-Process node '" + std::string(target)
                      + "' (" + kindName(specs[it->second].kind) + ")";
            return out;
        }
        out.enabled[it->second] = 0u;
    }

    if (!verifyConservationContract(specs, out.enabled, out.error)) return out;

    out.canonical = specs.size() == CanonicalNodes.size();
    for (size_t i = 0; out.canonical && i < specs.size(); ++i) {
        if (specs[i].id != CanonicalNodes[i].id) out.canonical = false;
    }
    out.valid = true;
    return out;
}

CompiledCascadePipeline compileCascadePipeline(const CascadePipelineConfig& config) {
    return validateCascadePipeline(canonicalCascadeNodes(), config);
}

const CompiledCascadePipeline& defaultCascadePipeline() noexcept {
    static const CompiledCascadePipeline DefaultPlan = compileCascadePipeline({});
    assert(DefaultPlan.valid && DefaultPlan.canonical);
    return DefaultPlan;
}

std::string formatCascadeFields(CascadeField mask) {
    struct Entry { CascadeField flag; const char* name; };
    constexpr std::array<Entry, 8> Names{{
        {F::Elevation, "Elevation"},
        {F::Bedrock, "Bedrock"},
        {F::Sediment, "Sediment"},
        {F::Water, "Water"},
        {F::Ice, "Ice"},
        {F::RiverDischarge, "RiverDischarge"},
        {F::Lithology, "Lithology"},
        {F::Slope, "Slope"},
    }};
    std::string out;
    for (const auto& entry : Names) {
        if (!hasField(mask, entry.flag)) continue;
        if (!out.empty()) out += ", ";
        out += entry.name;
    }
    return out.empty() ? std::string("None") : out;
}

std::string formatCascadePipeline(const CompiledCascadePipeline& plan, bool mermaid) {
    std::ostringstream ss;
    if (mermaid) {
        ss << "flowchart TD\n";
        for (size_t i = 0; i < plan.nodes.size(); ++i) {
            const auto& n = plan.nodes[i];
            const bool en = i < plan.enabled.size() && plan.enabled[i] != 0u;
            ss << "    n" << i << "[\"" << n.id << " (" << kindName(n.kind)
               << (en ? "" : ", disabled") << ")\"]\n";
        }
        for (size_t i = 0; i < plan.nodes.size(); ++i) {
            for (std::string_view dep : plan.nodes[i].after) {
                if (dep.empty()) continue;
                const int depIdx = plan.indexOf(dep);
                if (depIdx >= 0) ss << "    n" << depIdx << " --> n" << i << "\n";
            }
        }
        return ss.str();
    }
    for (size_t i = 0; i < plan.nodes.size(); ++i) {
        const auto& n = plan.nodes[i];
        const bool en = i < plan.enabled.size() && plan.enabled[i] != 0u;
        ss << i << ". " << n.id << " [" << kindName(n.kind) << (en ? "" : ", DISABLED")
           << "] R={" << formatCascadeFields(n.reads)
           << "} W={" << formatCascadeFields(n.writes) << "}\n";
    }
    return ss.str();
}

} // namespace derivean::geomorphology
