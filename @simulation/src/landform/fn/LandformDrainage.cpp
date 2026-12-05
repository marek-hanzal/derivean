#include "landform/fn/LandformFlowInternal.hpp"

#include "core/fn/Exact.hpp"
#include "grid/type/DetailGrid.hpp"
#include "hydrology/constant/Fluvial.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::landform {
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
    const double index = cover * (SamplesPerShieldingDepth / hydrology::FluvialCoverShieldingM);
    if (index >= Samples) return 0.0;
    const int bin = int(index);
    return std::fma(index - bin, exposure[bin + 1] - exposure[bin], exposure[bin]);
}

void routeLandformInto(detail::FlowGraph& graph, const grid::DetailGrid& grid, std::span<const LandformColumn> column,
                       std::span<const LandformLayers> relief, core::Workers* workers) {
    const int n = int(column.size());
    auto& discharge = graph.discharge;
    auto& z = graph.elevation;
    auto& links = graph.links;
    auto& drains = graph.drains;
    auto& visited = graph.visited;
    auto& filled = graph.filled;
    auto& spillDown = graph.spillDown;
    auto& spillSlot = graph.spillSlot;
    auto& spillOutlet = graph.spillOutlet;
    discharge.resize(size_t(n)); z.resize(size_t(n)); drains.resize(size_t(n));
    visited.resize(size_t(n)); filled.resize(size_t(n)); spillDown.resize(size_t(n));
    spillSlot.resize(size_t(n)); spillOutlet.resize(size_t(n)); links.resize(size_t(n));

    constexpr int BlockSize = 4096;
    const int blocks = (n + BlockSize - 1) / BlockSize;
    graph.blockSeeds.resize(size_t(blocks));
    graph.blockDrains.assign(size_t(blocks), 0);

    const auto initBlock = [&](int b0, int b1) {
        for (int bi = b0; bi < b1; ++bi) {
            const int begin = bi * BlockSize, end = std::min(begin + BlockSize, n);
            auto& seeds = graph.blockSeeds[size_t(bi)];
            seeds.clear();
            int32_t localDrains = 0;
            for (int i = begin; i < end; ++i) {
                const size_t ui = size_t(i);
                const auto& c = column[ui];
                const auto& h = relief[ui];
                const float zi = std::max(c.head, c.ground + h[0] + h[1] + h[2] + h[3]);
                z[ui] = zi;
                const uint8_t d = (c.solid && !c.submerged) ? 1 : 0;
                drains[ui] = d; localDrains += d;
                discharge[ui] = d ? double(c.runoff) : 0.0;
                spillDown[ui] = -1; spillSlot[ui] = -1;
                if (c.submerged) {
                    visited[ui] = 1; filled[ui] = double(zi); spillOutlet[ui] = i;
                    for (int32_t j : grid.neighbors[ui]) {
                        if (j < 0) break;
                        if (column[size_t(j)].solid && !column[size_t(j)].submerged) {
                            seeds.emplace_back(double(zi), i); break;
                        }
                    }
                } else {
                    visited[ui] = 0; filled[ui] = 0.0; spillOutlet[ui] = -1;
                }
            }
            graph.blockDrains[size_t(bi)] = localDrains;
        }
    };
    if (workers && blocks > 1) workers->parallelFor(blocks, initBlock, 1);
    else initBlock(0, blocks);

    int32_t totalDrains = 0;
    for (int bi = 0; bi < blocks; ++bi) totalDrains += graph.blockDrains[size_t(bi)];
    graph.totalDrains = totalDrains;
    if (totalDrains == 0) { graph.pfOrder.clear(); return; }

    detail::runPriorityFlood(graph, grid, column);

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
    detail::forLandformVertices(workers, n, prepare);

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

LandformDrainage collectDrainage(const grid::DetailGrid& grid, std::span<const LandformColumn> column,
                                 const detail::FlowGraph& graph, core::Workers* workers) {
    const int n = int(column.size());
    LandformDrainage result{graph.elevation, std::vector<LandformDrain>(size_t(n))};
    detail::forLandformVertices(workers, n, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const size_t ui = size_t(i);
            if (column[ui].submerged) {
                result.reach[ui].outlet = i;
                result.reach[ui].downstream = -1;
                result.reach[ui].dischargeM3Yr = 0.0;
            } else if (graph.drains[ui]) {
                result.reach[ui].dischargeM3Yr = double(column[ui].runoff);
            }
        }
    });
    if (graph.totalDrains == 0) return result;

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

} // namespace

std::vector<LandformFlow> routeLandformRunoff(const grid::DetailGrid& grid,
                                              std::span<const LandformColumn> column,
                                              std::span<const LandformLayers> advected,
                                              core::Workers* workers,
                                              LandformDrainage* drainageOut) {
    auto& tlsGraph = detail::sharedFlowGraph();
    routeLandformInto(tlsGraph, grid, column, advected, workers);
    if (drainageOut) *drainageOut = collectDrainage(grid, column, tlsGraph, workers);
    std::vector<LandformFlow> result(column.size());
    if (tlsGraph.totalDrains == 0) return result;
    const auto& discharge = tlsGraph.discharge;
    const auto& links = tlsGraph.links;

    detail::forLandformVertices(workers, int(column.size()), [&](int begin, int end) {
        const double inverseWidth = 1.0 / grid.meanSpacing;
        for (int i = begin; i < end; ++i) {
            const double q = discharge[size_t(i)];
            if (q <= 0.0) continue;
            const auto& c = column[size_t(i)];
            const auto& h = advected[size_t(i)];
            const double cover = std::max(0.0, double(c.base[2] + c.base[3] + h[2] + h[3]));
            const double exposure = exposedRock(cover);
            const double power = std::sqrt(q * inverseWidth) * links[size_t(i)].slope;
            const double settling = hydrology::FluvialSettlingMPerYear * grid.area[size_t(i)];
            const double deposit = links[size_t(i)].slope > 0.0f ? q * (settling / (q + settling)) : q;
            result[size_t(i)] = {float(power * exposure), float(power * (1.0 - exposure)),
                                 float(deposit / grid.area[size_t(i)])};
        }
    });
    return result;
}

LandformDrainage routeLandformChannels(const grid::DetailGrid& grid, std::span<const LandformColumn> column,
                                       std::span<const LandformLayers> relief, core::Workers* workers) {
    auto& tlsGraph = detail::sharedFlowGraph();
    routeLandformInto(tlsGraph, grid, column, relief, workers);
    return collectDrainage(grid, column, tlsGraph, workers);
}

} // namespace derivean::landform
