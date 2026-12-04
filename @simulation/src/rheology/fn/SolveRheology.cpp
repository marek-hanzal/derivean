#include "rheology/fn/Rheology.hpp"
#include "rheology/fn/RheologyInternal.hpp"

#include "grid/type/IcoGrid.hpp"

namespace derivean::rheology {

void RheologyWorkspaceDeleter::operator()(RheologyWorkspace* ws) const noexcept {
    delete ws;
}

RheologyWorkspacePtr makeRheologyWorkspace() {
    auto ws = RheologyWorkspacePtr(new RheologyWorkspace());
    ws->lidWs = makeLidMomentumWorkspace();
    return ws;
}

void solveRheology(const RheologyContext& ctx, double dtYears, core::Workers* workers,
                   LidFlow& flow, RheologyWorkspace* externalWs) {
    const grid::IcoGrid& grid = ctx.grid;
    const int n = grid.cells;
    RheologyWorkspacePtr localWs;
    RheologyWorkspace* wsPtr = externalWs;
    if (!wsPtr) {
        localWs = makeRheologyWorkspace();
        wsPtr = localWs.get();
    } else if (!wsPtr->lidWs) {
        wsPtr->lidWs = makeLidMomentumWorkspace();
    }
    auto& ws = *wsPtr;

    prepareColumnsAndProfiles(ctx, dtYears, workers, ws);

    flow.flux.assign(grid.edges.size(), 0.0);
    double lidIntegral = 0.0, area = 0.0;
    for (int i = 0; i < n; ++i) {
        lidIntegral += ws.cachedLid[std::size_t(i)] * grid.area[std::size_t(i)];
        area += grid.area[std::size_t(i)];
    }
    ctx.lithosphereM = lidIntegral / area;
    ctx.lastForceError = 0.0;
    ctx.lastSolveConverged = true;
    if (lidIntegral <= 0.0) {
        flow.compression.clear();
        flow.localizedClosing.clear();
        flow.localizedOpening.clear();
        return;
    }

    auto& geometry = ctx.lidGeometry;
    if (!geometry) geometry = prepareLidMomentumGeometry(grid, workers);
    const auto& forcing = prepareLidMomentumForcing(grid, ws.cachedLid, ws.basalTarget, ws.columnStress,
                                                    ctx.slabPull, *geometry, ws.basalDragScale, workers,
                                                    *ws.lidWs, ctx.passiveDragScale, ctx.triCompliance);
    const bool reuseCachedState = runAndersonPicard(ctx, *geometry, forcing, workers, ws);
    updateDamageAndRates(ctx, dtYears, workers, ws);
    projectEdgeFluxAndContact(ctx, *geometry, workers, ws, flow, reuseCachedState);
}

LidFlow solveRheology(const RheologyContext& ctx, double dtYears, core::Workers* workers) {
    LidFlow flow;
    solveRheology(ctx, dtYears, workers, flow, nullptr);
    return flow;
}

} // namespace derivean::rheology
