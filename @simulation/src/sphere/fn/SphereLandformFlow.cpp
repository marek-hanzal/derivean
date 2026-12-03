// Deterministic L7 Priority-Flood depression breaching, Quinn MFD runoff routing,
// and continuous drainage-tree collection sharing one graph (396 lines; credits/landscape.md).
#include "sphere/fn/SphereLandformFlow.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "sphere/constant/Fluvial.hpp"
#include "sphere/type/SphereDetail.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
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
            value[i] = core::exact::exp(-double(i) / SamplesPerShieldingDepth);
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
    std::vector<double> filled;
    std::vector<FlowLinks> links;
    std::vector<int32_t> spillDown;
    std::vector<int8_t> spillSlot;
    std::vector<int32_t> spillOutlet;
    std::vector<int32_t> pfOrder; // downstream-first Priority-Flood order
    std::vector<uint8_t> drains;
    std::vector<uint8_t> visited;
    std::vector<std::pair<double, int32_t>> heap;
    std::vector<int32_t> pitQueue;
};

template<class Fn>
void forLandformVertices(core::Workers* workers, int count, const Fn& fn) {
    if (workers && count >= 4096) workers->parallelFor(count, fn, 1024);
    else fn(0, count);
}

// Deterministic Priority-Flood depression filling and shortest-path breaching
// (Barnes, Lehman & Mulla 2014, Algorithm 2; credits/landscape.md) seeded from
// all submerged marine and L5 endorheic-lake outlets, tie-broken by vertex index.
void runPriorityFlood(FlowGraph& graph, const SphereDetailGrid& grid, std::span<const LandformColumn> column) {
    const int n = int(column.size());
    using Entry = std::pair<double, int32_t>;
    auto& heap = graph.heap;
    auto& pitQueue = graph.pitQueue;
    auto& visited = graph.visited;
    auto& filled = graph.filled;
    auto& spillDown = graph.spillDown;
    auto& spillSlot = graph.spillSlot;
    auto& spillOutlet = graph.spillOutlet;
    auto& pfOrder = graph.pfOrder;
    const auto& z = graph.elevation;
    const auto& drains = graph.drains;

    visited.assign(size_t(n), 0);
    filled.assign(size_t(n), 0.0);
    spillDown.assign(size_t(n), -1);
    spillSlot.assign(size_t(n), -1);
    spillOutlet.assign(size_t(n), -1);
    pfOrder.clear();
    if (pfOrder.capacity() < size_t(n)) pfOrder.reserve(size_t(n));
    heap.clear();
    pitQueue.clear();

    // 4-ary min-heap on (filledElevation, vertexIndex) for deterministic pop order.
    const auto heapPush = [&](Entry item) {
        size_t i = heap.size();
        heap.push_back(item);
        while (i > 0) {
            const size_t p = (i - 1) >> 2;
            if (!(item < heap[p])) break;
            heap[i] = heap[p];
            i = p;
        }
        heap[i] = item;
    };
    const auto heapPop = [&]() -> Entry {
        const Entry top = heap[0];
        const Entry last = heap.back();
        heap.pop_back();
        const size_t sz = heap.size();
        if (sz > 0) {
            size_t i = 0;
            for (;;) {
                const size_t c0 = (i << 2) + 1;
                if (c0 >= sz) break;
                size_t best = c0;
                const size_t cEnd = std::min(sz, c0 + 4);
                for (size_t c = c0 + 1; c < cEnd; ++c)
                    if (heap[c] < heap[best]) best = c;
                if (!(heap[best] < last)) break;
                heap[i] = heap[best];
                i = best;
            }
            heap[i] = last;
        }
        return top;
    };
    const auto heapBuild = [&]() {
        const size_t sz = heap.size();
        if (sz <= 1) return;
        for (size_t start = ((sz - 2) >> 2) + 1; start-- > 0;) {
            const Entry item = heap[start];
            size_t i = start;
            for (;;) {
                const size_t c0 = (i << 2) + 1;
                if (c0 >= sz) break;
                size_t best = c0;
                const size_t cEnd = std::min(sz, c0 + 4);
                for (size_t c = c0 + 1; c < cEnd; ++c)
                    if (heap[c] < heap[best]) best = c;
                if (!(heap[best] < item)) break;
                heap[i] = heap[best];
                i = best;
            }
            heap[i] = item;
        }
    };

    for (int32_t i = 0; i < n; ++i) {
        if (!column[size_t(i)].submerged) continue;
        visited[size_t(i)] = 1;
        const double zi = double(z[size_t(i)]);
        filled[size_t(i)] = zi;
        spillOutlet[size_t(i)] = i;
        for (int32_t j : grid.neighbors[size_t(i)]) {
            if (j < 0) break;
            if (drains[size_t(j)]) {
                heap.push_back({zi, i});
                break;
            }
        }
    }
    heapBuild();

    const auto drainQueues = [&]() {
        size_t pitHead = 0;
        while (pitHead < pitQueue.size() || !heap.empty()) {
            const int32_t c = pitHead < pitQueue.size() ? pitQueue[pitHead++] : heapPop().second;
            pfOrder.push_back(c);
            const double fc = filled[size_t(c)];
            const int32_t outlet = spillOutlet[size_t(c)];
            for (int32_t j : grid.neighbors[size_t(c)]) {
                if (j < 0) break;
                if (visited[size_t(j)] || !drains[size_t(j)]) continue;
                visited[size_t(j)] = 1;
                spillDown[size_t(j)] = c;
                spillOutlet[size_t(j)] = outlet;
                const auto& jNbrs = grid.neighbors[size_t(j)];
                for (size_t s = 0; s < jNbrs.size(); ++s) {
                    if (jNbrs[s] == c) {
                        spillSlot[size_t(j)] = int8_t(s);
                        break;
                    }
                }
                const double zj = double(z[size_t(j)]);
                if (zj <= fc) {
                    filled[size_t(j)] = fc;
                    pitQueue.push_back(j);
                } else {
                    filled[size_t(j)] = zj;
                    heapPush({zj, j});
                }
            }
        }
        pitQueue.clear();
    };

    drainQueues();

    // Fallback for dry planets or magma-isolated solid islands with no submerged boundary:
    // anchor each remaining component at its lowest vertex (tie-broken by index).
    for (;;) {
        int32_t seed = -1;
        double bestZ = 0.0;
        for (int32_t i = 0; i < n; ++i) {
            if (!drains[size_t(i)] || visited[size_t(i)]) continue;
            const double zi = double(z[size_t(i)]);
            if (seed < 0 || zi < bestZ) {
                seed = i;
                bestZ = zi;
            }
        }
        if (seed < 0) break;
        visited[size_t(seed)] = 1;
        filled[size_t(seed)] = bestZ;
        heapPush({bestZ, seed});
        drainQueues();
    }
}

void routeLandformInto(FlowGraph& graph, const SphereDetailGrid& grid, std::span<const LandformColumn> column,
                       std::span<const LandformLayers> relief, core::Workers* workers) {
    const int n = int(column.size());
    auto& discharge = graph.discharge;
    auto& z = graph.elevation;
    auto& links = graph.links;
    auto& drains = graph.drains;
    discharge.resize(size_t(n));
    z.resize(size_t(n));
    drains.assign(size_t(n), 0);
    links.resize(size_t(n));

    const auto surface = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const auto& c = column[size_t(i)];
            const auto& h = relief[size_t(i)];
            z[size_t(i)] = std::max(c.head, c.ground + h[0] + h[1] + h[2] + h[3]);
            drains[size_t(i)] = c.solid && !c.submerged;
            discharge[size_t(i)] = drains[size_t(i)] ? double(c.runoff) : 0.0;
        }
    };
    forLandformVertices(workers, n, surface);
    runPriorityFlood(graph, grid, column);

    const auto& filled = graph.filled;
    const auto& spillSlot = graph.spillSlot;
    const auto prepare = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            auto& link = links[size_t(i)];
            link = {};
            if (!drains[size_t(i)]) continue;
            const double fi = filled[size_t(i)];
            double total = 0.0;
            double slopeSqSum = 0.0;
            const auto& nbrs = grid.neighbors[size_t(i)];
            for (size_t k = 0; k < nbrs.size(); ++k) {
                const int j = nbrs[k];
                if (j < 0) break;
                if (!drains[size_t(j)] && !column[size_t(j)].submerged) continue;
                const double drop = fi - filled[size_t(j)];
                if (drop <= 0.0) continue;
                const double slope = drop * double(grid.inverseDistance[size_t(i)][k]);
                link.share[k] = float(slope);
                slopeSqSum += slope * slope;
                total += slope;
            }
            if (total > 0.0) {
                // Split flow among all downhill faces on the depression-filled surface.
                // The near-equilateral mesh uses equal contour widths (Quinn et al. 1991, credits/landscape.md).
                const double inverse = 1.0 / total;
                for (auto& share : link.share) share = float(double(share) * inverse);
                link.slope = float(slopeSqSum * inverse);
            } else if (spillSlot[size_t(i)] >= 0) {
                // Inside a filled hollow or flat, spill 100% along the Priority-Flood breach link
                // with zero water-surface slope so depressions trap sediment without dropping flow.
                link.share[size_t(spillSlot[size_t(i)])] = 1.0f;
                link.slope = 0.0f;
            }
        }
    };
    forLandformVertices(workers, n, prepare);

    // Every outgoing link (strictly lower filled elevation or Priority-Flood spillDown)
    // points strictly earlier in pfOrder, so reverse pfOrder is an exact deterministic
    // upstream-first topological sweep independent of worker count.
    for (auto it = graph.pfOrder.rbegin(); it != graph.pfOrder.rend(); ++it) {
        const int i = *it;
        if (!drains[size_t(i)]) continue;
        const double qi = discharge[size_t(i)];
        if (qi <= 0.0) continue;
        const auto& link = links[size_t(i)];
        const auto& nbrs = grid.neighbors[size_t(i)];
        for (size_t k = 0; k < link.share.size(); ++k) {
            const float part = link.share[k];
            if (part <= 0.0f) continue;
            const int j = nbrs[k];
            discharge[size_t(j)] += qi * double(part);
        }
    }
}

LandformDrainage collectDrainage(const SphereDetailGrid& grid, std::span<const LandformColumn> column,
                                 const FlowGraph& graph) {
    const size_t n = column.size();
    LandformDrainage result{graph.elevation, std::vector<LandformDrain>(n)};
    for (size_t i = 0; i < n; ++i) {
        if (column[i].submerged) {
            result.reach[i].outlet = int32_t(i);
            result.reach[i].downstream = -1;
            result.reach[i].dischargeM3Yr = 0.0;
        } else if (graph.drains[i]) {
            result.reach[i].dischargeM3Yr = double(column[i].runoff);
        }
    }

    // Build a strictly acyclic single-flow drainage tree from the Priority-Flood surface
    // (steepest downhill neighbor, tie-broken by vertex index, falling back to spillDown
    // across depressions and flats) so every continental vertex reaches a real outlet.
    for (const int32_t i : graph.pfOrder) {
        if (!graph.drains[size_t(i)]) continue;
        const double fi = graph.filled[size_t(i)];
        const bool hasOutlet = graph.spillOutlet[size_t(i)] >= 0;
        const auto& nbrs = grid.neighbors[size_t(i)];
        int32_t bestDown = -1;
        double bestSlope = 0.0;
        for (size_t k = 0; k < nbrs.size(); ++k) {
            const int32_t j = nbrs[k];
            if (j < 0) break;
            if (!graph.drains[size_t(j)] && !column[size_t(j)].submerged) continue;
            if (hasOutlet && result.reach[size_t(j)].outlet < 0) continue;
            const double drop = fi - graph.filled[size_t(j)];
            if (drop <= 0.0) continue;
            const double slope = drop * double(grid.inverseDistance[size_t(i)][k]);
            if (slope > bestSlope || (slope == bestSlope && bestDown >= 0 && j < bestDown)) {
                bestSlope = slope;
                bestDown = j;
            }
        }
        if (bestDown < 0) bestDown = graph.spillDown[size_t(i)];
        result.reach[size_t(i)].downstream = bestDown;
        if (bestDown >= 0) result.reach[size_t(i)].outlet = result.reach[size_t(bestDown)].outlet;
    }

    // Accumulate 100% of continental runoff upstream-first along the continuous drainage tree.
    for (auto it = graph.pfOrder.rbegin(); it != graph.pfOrder.rend(); ++it) {
        const int32_t i = *it;
        if (!graph.drains[size_t(i)]) continue;
        const int32_t down = result.reach[size_t(i)].downstream;
        if (down >= 0) result.reach[size_t(down)].dischargeM3Yr += result.reach[size_t(i)].dischargeM3Yr;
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
                                            core::Workers* workers,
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
                                      std::span<const LandformLayers> relief, core::Workers* workers) {
    auto& tlsGraph = sharedFlowGraph();
    routeLandformInto(tlsGraph, grid, column, relief, workers);
    return collectDrainage(grid, column, tlsGraph);
}

} // namespace derivean::sim
