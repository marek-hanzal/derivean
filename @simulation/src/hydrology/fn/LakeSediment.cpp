#include "hydrology/fn/RiversInternal.hpp"

#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>

namespace derivean::hydrology::detail {

double registerOpenLakeMembers(const HydrologyContext& ctx, RiverWorkspace& ws,
                               int32_t outlet, int32_t lakeIndex, int32_t below,
                               double overflow, bool settling) {
    const grid::IcoGrid& grid = ctx.grid;
    const size_t n = size_t(grid.cells);
    auto& flow = ws.flow;
    const auto& lake = ws.lakes[size_t(lakeIndex)];
    const double outletLevel = ctx.hydrology.freshwaterLevel[size_t(outlet)];
    const bool outletOpenWet = !settling && below >= 0 && overflow > 0.0
        && outletLevel > double(ctx.topography.elevation[size_t(outlet)]);
    double basinVol = 0.0;
    if (!outletOpenWet) {
        for (int32_t member : lake.floor) {
            const size_t mi = size_t(member);
            basinVol += std::max(0.0, ctx.hydrology.freshwaterLevel[mi] - double(ctx.topography.elevation[mi])) * grid.area[mi];
        }
        return basinVol;
    }

    if (ws.lakeVisited.size() != n) ws.lakeVisited.assign(n, 0);
    ws.lakeBfsQueue.assign(1, outlet);
    ws.lakeVisited[size_t(outlet)] = 1;
    for (size_t q = 0; q < ws.lakeBfsQueue.size(); ++q) {
        const int32_t cur = ws.lakeBfsQueue[q];
        for (uint8_t d = 0; d < grid.degree[size_t(cur)]; ++d) {
            const int32_t nb = grid.neighbors[size_t(cur)][d];
            const size_t nbi = size_t(nb);
            if (ws.lakeVisited[nbi] || ws.lakeOf[nbi] != lakeIndex
                || ctx.hydrology.freshwaterLevel[nbi] != outletLevel
                || ctx.hydrology.freshwaterLevel[nbi] <= double(ctx.topography.elevation[nbi])) continue;
            ws.lakeVisited[nbi] = 1;
            ws.lakeBfsQueue.push_back(nb);
        }
    }
    std::sort(ws.lakeBfsQueue.begin(), ws.lakeBfsQueue.end());
    flow.lakeMemberBegin[size_t(outlet)] = uint32_t(flow.lakeWetMembers.size());
    for (int32_t member : ws.lakeBfsQueue) {
        const size_t mi = size_t(member);
        ws.lakeVisited[mi] = 0;
        flow.lakeOutlet[mi] = outlet;
        flow.lakeWetMembers.push_back(member);
        basinVol += (outletLevel - double(ctx.topography.elevation[mi])) * grid.area[mi];
    }
    flow.lakeMemberEnd[size_t(outlet)] = uint32_t(flow.lakeWetMembers.size());
    return basinVol;
}

bool depositOpenLakeLoad(HydrologyContext& ctx, RiverWorkspace& ws, size_t outlet,
                         const SedimentLoad& laid, std::span<tectonics::SurfaceExchange> exchange) {
    if (outlet >= ws.flow.lakeMemberBegin.size() || outlet >= ws.flow.lakeMemberEnd.size()) return false;
    const uint32_t begin = ws.flow.lakeMemberBegin[outlet];
    const uint32_t end = ws.flow.lakeMemberEnd[outlet];
    if (end <= begin + 1 || !(laid.total() > 0.0)) return false;

    const grid::IcoGrid& grid = ctx.grid;
    double totalVol = 0.0;
    for (uint32_t idx = begin; idx < end; ++idx) {
        const size_t m = size_t(ws.flow.lakeWetMembers[idx]);
        totalVol += std::max(0.0, ctx.hydrology.freshwaterLevel[m] - double(ctx.topography.elevation[m])) * grid.area[m];
    }
    if (!(totalVol > 0.0)) return false;

    SedimentLoad rem = laid;
    for (uint32_t idx = begin; idx < end; ++idx) {
        const size_t m = size_t(ws.flow.lakeWetMembers[idx]);
        const bool isLast = (idx + 1 == end);
        const double memberVol = std::max(0.0, ctx.hydrology.freshwaterLevel[m] - double(ctx.topography.elevation[m])) * grid.area[m];
        const double share = memberVol / totalVol;
        SedimentLoad add{};
        for (size_t c = 0; c < GrainClassCount; ++c) {
            add.felsic[c] = std::max(0.0, isLast ? rem.felsic[c] : std::min(rem.felsic[c], laid.felsic[c] * share));
            add.basalt[c] = std::max(0.0, isLast ? rem.basalt[c] : std::min(rem.basalt[c], laid.basalt[c] * share));
            rem.felsic[c] -= add.felsic[c];
            rem.basalt[c] -= add.basalt[c];
        }
        const double f = add.totalFelsic(), b = add.totalBasalt();
        if (!(f > 0.0) && !(b > 0.0)) continue;
        const double priorF = ctx.crust.sediment[m], priorB = ctx.crust.basaltSediment[m];
        ctx.crust.sediment[m] = priorF + f;
        ctx.crust.basaltSediment[m] = priorB + b;
        recordSurfaceGrainDeposit(ctx, m, priorF, priorB, add);
        if (!exchange.empty()) {
            exchange[m].depositedM3[0] += ctx.crust.sediment[m] - priorF;
            exchange[m].depositedM3[1] += ctx.crust.basaltSediment[m] - priorB;
        }
        ws.depositedLoad[m] += add;
        ctx.deposited += tectonics::sedimentVolume(f, b);
    }
    return true;
}

} // namespace derivean::hydrology::detail
