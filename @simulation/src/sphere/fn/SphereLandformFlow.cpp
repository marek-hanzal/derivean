#include "sphere/fn/SphereLandformFlow.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "sphere/constant/Fluvial.hpp"
#include "sphere/type/SphereDetail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace derivean::sim {
namespace {

// Shielding varies on a metre scale. The table keeps the per-vertex sweep
// in multiply/add arithmetic and uses the same exponential as the reach law.
double exposedRock(double cover) {
    constexpr int SamplesPerShieldingDepth = 64;
    constexpr int Samples = 16 * SamplesPerShieldingDepth;
    static const auto exposure = [] {
        std::array<double, Samples + 1> value{};
        for (int i = 0; i <= Samples; ++i)
            value[i] = exact::exp(-double(i) / SamplesPerShieldingDepth);
        return value;
    }();
    const double index = cover * (SamplesPerShieldingDepth / FluvialCoverShieldingM);
    if (index >= Samples) return 0.0;
    const int bin = int(index);
    return std::fma(index - bin, exposure[bin + 1] - exposure[bin], exposure[bin]);
}

struct FlowLinks {
    std::array<float, 6> share{};
    float slope{};
};

struct FlowGraph {
    std::vector<double> discharge;
    std::vector<float> elevation;
    std::vector<FlowLinks> links;
    std::vector<uint8_t> upstream;
    std::vector<int32_t> upstreamFirst;
    std::vector<uint8_t> drains;
};

template<class Fn>
void forLandformVertices(Workers* workers, int count, const Fn& fn) {
    if (workers && count >= 4096) workers->parallelFor(count, fn, 1024);
    else fn(0, count);
}

void routeLandformInto(FlowGraph& graph, const SphereDetailGrid& grid, std::span<const LandformColumn> column,
                       std::span<const LandformLayers> relief, Workers* workers) {
    const int n = int(column.size());
    auto& [discharge, z, links, upstream, ready, drains] = graph;
    discharge.resize(size_t(n));
    z.resize(size_t(n));
    drains.assign(static_cast<size_t>(n), 0);
    links.resize(size_t(n));
    upstream.assign(size_t(n), 0);
    ready.clear();

    const auto surface = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const auto& c = column[size_t(i)];
            const auto& h = relief[size_t(i)];
            z[size_t(i)] = std::max(c.head, c.ground + h[0] + h[1] + h[2] + h[3]);
            drains[size_t(i)] = c.solid && !c.submerged;
            discharge[size_t(i)] = c.runoff;
        }
    };
    const auto prepare = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            auto& link = links[size_t(i)];
            link = {};
            if (!drains[size_t(i)]) continue;
            float total = 0.0f;
            uint8_t upCount = 0;
            for (size_t k = 0; k < grid.neighbors[size_t(i)].size(); ++k) {
                const int j = grid.neighbors[size_t(i)][k];
                if (j < 0) break;
                const float drop = z[size_t(i)] - z[size_t(j)];
                if (drop < 0.0f && drains[size_t(j)]) ++upCount;
                if (drop <= 0.0f) continue;
                const float slope = drop * grid.inverseDistance[size_t(i)][k];
                link.share[k] = slope;
                link.slope += slope * slope;
                total += slope;
            }
            upstream[size_t(i)] = upCount;
            // Split flow among all downhill faces. The near-equilateral
            // mesh uses equal contour widths (Quinn et al., credits/landscape.md).
            if (total <= 0.0f) continue;
            const float inverse = 1.0f / total;
            for (auto& share : link.share) share *= inverse;
            link.slope *= inverse;
        }
    };
    forLandformVertices(workers, n, surface);
    forLandformVertices(workers, n, prepare);

    // Descending links form a DAG. A fixed ready order gives the same
    // rounding and relief for any worker count.
    if (ready.capacity() < size_t(n)) ready.reserve(size_t(n));
    for (int i = 0; i < n; ++i)
        if (drains[size_t(i)] && upstream[size_t(i)] == 0) ready.push_back(i);
    for (size_t next = 0; next < ready.size(); ++next) {
        const int i = ready[next];
        const auto& link = links[size_t(i)];
        if (link.slope <= 0.0f) continue;
        for (size_t k = 0; k < link.share.size(); ++k) {
            const float part = link.share[k];
            if (part <= 0.0f) continue;
            const int j = grid.neighbors[size_t(i)][k];
            discharge[size_t(j)] += discharge[size_t(i)] * part;
            if (drains[size_t(j)] && --upstream[size_t(j)] == 0) ready.push_back(j);
        }
    }
}

LandformDrainage collectDrainage(const SphereDetailGrid& grid, std::span<const LandformColumn> column,
                                 const FlowGraph& graph) {
    LandformDrainage result{graph.elevation, std::vector<LandformDrain>(column.size())};
    for (size_t i = 0; i < column.size(); ++i)
        if (column[i].submerged) result.reach[i].outlet = int32_t(i);

    // Follow the largest real flux with an outlet. Flow trapped in a fine
    // hollow remains part of the regional balance until that hollow is resolved.
    for (auto it = graph.upstreamFirst.rbegin(); it != graph.upstreamFirst.rend(); ++it) {
        const int i = *it;
        if (graph.discharge[size_t(i)] <= 0.0) continue;
        const auto& link = graph.links[size_t(i)];
        auto& reach = result.reach[size_t(i)];
        float strongest = 0.0f;
        for (size_t k = 0; k < link.share.size(); ++k) {
            if (link.share[k] <= strongest) continue;
            const int j = grid.neighbors[size_t(i)][k];
            if (result.reach[size_t(j)].outlet < 0) continue;
            strongest = link.share[k];
            reach = {j, result.reach[size_t(j)].outlet, graph.discharge[size_t(i)] * strongest};
        }
    }
    return result;
}

FlowGraph& sharedFlowGraph() {
    static thread_local FlowGraph tlsGraph;
    return tlsGraph;
}

} // namespace

std::vector<LandformFlow> routeLandformRunoff(const SphereDetailGrid& grid,
                                            std::span<const LandformColumn> column,
                                            std::span<const LandformLayers> advected,
                                            Workers* workers,
                                            LandformDrainage* drainageOut) {
    auto& tlsGraph = sharedFlowGraph();
    routeLandformInto(tlsGraph, grid, column, advected, workers);
    if (drainageOut) *drainageOut = collectDrainage(grid, column, tlsGraph);
    const auto& discharge = tlsGraph.discharge;
    const auto& links = tlsGraph.links;
    std::vector<LandformFlow> result(column.size());

    forLandformVertices(workers, int(column.size()), [&](int begin, int end) {
        const double inverseWidth = 1.0 / grid.meanSpacing;
        for (int i = begin; i < end; ++i) {
            const double q = discharge[size_t(i)];
            if (q <= 0.0) continue;
            const auto& c = column[size_t(i)];
            const auto& h = advected[size_t(i)];
            const double cover = std::max(0.0, double(c.base[2] + c.base[3] + h[2] + h[3]));
            const double exposure = exposedRock(cover);
            // Unit-discharge stream power weights within a parent reach.
            // The accepted source volume still comes from the regional solve.
            const double power = std::sqrt(q * inverseWidth) * links[size_t(i)].slope;
            const double settling = FluvialSettlingMPerYear * grid.area[size_t(i)];
            const double deposit = links[size_t(i)].slope > 0.0f ? q * (settling / (q + settling)) : q;
            result[size_t(i)] = {float(power * exposure), float(power * (1.0 - exposure)),
                                 float(deposit / grid.area[size_t(i)])};
        }
    });
    return result;
}

LandformDrainage routeLandformChannels(const SphereDetailGrid& grid, std::span<const LandformColumn> column,
                                      std::span<const LandformLayers> relief, Workers* workers) {
    auto& tlsGraph = sharedFlowGraph();
    routeLandformInto(tlsGraph, grid, column, relief, workers);
    return collectDrainage(grid, column, tlsGraph);
}

} // namespace derivean::sim
