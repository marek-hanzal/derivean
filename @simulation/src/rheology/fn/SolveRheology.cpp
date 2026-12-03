#include "rheology/fn/Rheology.hpp"
#include "rheology/fn/RheologyInternal.hpp"

#include "planet/type/Planet.hpp"

namespace derivean::rheology {

void RheologyWorkspaceDeleter::operator()(RheologyWorkspace* ws) const noexcept {
    delete ws;
}

RheologyWorkspacePtr makeRheologyWorkspace() {
    auto ws = RheologyWorkspacePtr(new RheologyWorkspace());
    ws->lidWs = makeLidMomentumWorkspace();
    return ws;
}

void solveRheology(planet::Planet& planet, double dtYears, tectonics::LidHeat lidHeat, core::Workers* workers,
                   LidFlow& flow, RheologyWorkspace* externalWs, SlabForcingFn slabForcing) {
    const grid::IcoGrid& grid = *planet.grid;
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

    prepareColumnsAndProfiles(planet, dtYears, lidHeat, workers, flow, ws, slabForcing);

    flow.flux.assign(grid.edges.size(), 0.0);
    double lidIntegral = 0.0, area = 0.0;
    for (int i = 0; i < n; ++i) {
        lidIntegral += ws.cachedLid[std::size_t(i)] * grid.area[std::size_t(i)];
        area += grid.area[std::size_t(i)];
    }
    planet.state.lithosphereM = lidIntegral / area;
    planet.tectonics.lastForceError = 0.0;
    planet.tectonics.lastSolveConverged = true;
    if (lidIntegral <= 0.0) {
        flow.compression.clear();
        flow.localizedClosing.clear();
        flow.localizedOpening.clear();
        return;
    }

    auto& geometry = planet.tectonics.lidGeometry;
    if (!geometry) geometry = prepareLidMomentumGeometry(grid, workers);
    const auto& forcing = prepareLidMomentumForcing(grid, ws.cachedLid, ws.basalTarget, ws.columnStress,
                                                    ws.slabPull, *geometry, ws.basalDragScale, workers,
                                                    *ws.lidWs, ws.passiveDragScale, ws.triCompliance);
    const bool reuseCachedState = runAndersonPicard(planet, *geometry, forcing, workers, ws);
    updateDamageAndRates(planet, dtYears, workers, ws);
    projectEdgeFluxAndContact(planet, *geometry, workers, ws, flow, reuseCachedState);
}

LidFlow solveRheology(planet::Planet& planet, double dtYears, tectonics::LidHeat lidHeat, core::Workers* workers,
                      SlabForcingFn slabForcing) {
    LidFlow flow;
    solveRheology(planet, dtYears, lidHeat, workers, flow, nullptr, slabForcing);
    return flow;
}

} // namespace derivean::rheology
