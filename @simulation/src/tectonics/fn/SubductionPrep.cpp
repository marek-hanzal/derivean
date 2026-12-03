#include "tectonics/fn/SubductionInternal.hpp"

#include "core/service/Workers.hpp"
#include "planet/type/Planet.hpp"
#include "isostasy/fn/ElasticThickness.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabPath.hpp"

#include <algorithm>

namespace derivean::tectonics {

void prepareSubductionColumns(const planet::Planet& planet, std::span<const uint8_t> openedCells,
                              std::span<const ColumnLoad> cachedColumnLoads, core::Workers* workers,
                              SubductionScratch& sc, bool& anyDisconnectedCell, double& maficHost) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    sc.columns.resize(std::size_t(n));
    const bool hasCachedLoads = cachedColumnLoads.size() == std::size_t(n);
    const bool needMaficHost = planet.carbon.carbonateMol > 0.0;
    constexpr int ColBlockSize = 2048;
    const int colBlocks = (n + ColBlockSize - 1) / ColBlockSize;
    sc.blockHasOpen.assign(std::size_t(colBlocks), 0);
    sc.blockMaficHost.assign(std::size_t(colBlocks), 0.0);
    const auto prepare = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            const int first = b * ColBlockSize;
            const int last = std::min(first + ColBlockSize, n);
            uint8_t hasOpen = 0;
            double localMafic = 0.0;
            for (int i = first; i < last; ++i) {
                if (needMaficHost) localMafic += planet.crust.basalt[std::size_t(i)] + planet.crust.basaltSediment[std::size_t(i)];
                const double lid = lithosphereDepthAt(planet, std::size_t(i));
                if (lid > 0.0) {
                    const ColumnLoad& load = hasCachedLoads
                        ? cachedColumnLoads[std::size_t(i)]
                        : subductionColumnAt(planet, std::size_t(i), lid);
                    const double intactTe = isostasy::effectiveElasticThicknessM(planet, std::size_t(i), false);
                    const double activePull = activeSlabPullThresholdKgPerM(intactTe, lid);
                    sc.columns[std::size_t(i)] = {lid, load.sinkingLidM, intactTe, activePull, load.sinking};
                    if (!openedCells.empty() && openedCells[std::size_t(i)]) hasOpen = 1;
                } else {
                    sc.columns[std::size_t(i)] = {lid, 0.0, 0.0, 0.0, {}};
                    hasOpen = 1;
                }
            }
            sc.blockHasOpen[std::size_t(b)] = hasOpen;
            sc.blockMaficHost[std::size_t(b)] = localMafic;
        }
    };
    if (workers && n >= 4096 && colBlocks > 1) workers->parallelFor(colBlocks, prepare);
    else prepare(0, colBlocks);
    anyDisconnectedCell = false;
    maficHost = 0.0;
    for (int b = 0; b < colBlocks; ++b) {
        anyDisconnectedCell |= (sc.blockHasOpen[std::size_t(b)] != 0);
        maficHost += sc.blockMaficHost[std::size_t(b)];
    }
}

void refreshSlabPathDynamics(planet::Planet& planet, const SubductionIntakeContext& ctx,
                             std::size_t initialPaths, bool isFirstSubstep, core::Workers* workers,
                             SubductionScratch& sc) {
    auto& paths = planet.tectonics.underthrust;
    const grid::IcoGrid& grid = *planet.grid;
    sc.stalledDeepPull.resize(initialPaths);
    sc.slotFed.assign(initialPaths, 0);
    sc.slotDipChanged.assign(initialPaths, 0);
    if (isFirstSubstep) {
        sc.slotDeferredSteps.assign(initialPaths, 0);
        sc.slotCachedWater.assign(initialPaths, -1.0);
    } else if (sc.slotDeferredSteps.size() < initialPaths) {
        sc.slotDeferredSteps.resize(initialPaths, 0);
        sc.slotCachedWater.resize(initialPaths, -1.0);
    }
    if (initialPaths > 0) {
        const auto refreshDip = [&](int begin, int end) {
            for (int slot = begin; slot < end; ++slot) {
                auto& contact = paths[std::size_t(slot)];
                if (contact.path.pending.empty()) continue;
                const auto& edge = grid.edges[std::size_t(contact.edge)];
                const int other = edge.left == contact.donor ? edge.right : edge.left;
                const SlabDynamics dyn = slabDynamicsForEdge(planet, ctx, sc, contact.donor, other, edge);
                if (contact.path.dipRad != dyn.dipRad) sc.slotDipChanged[std::size_t(slot)] = 1;
                contact.path.dipRad = dyn.dipRad;
                contact.path.rollbackPropensity = dyn.rollbackPropensity;
                contact.path.rollbackSpeedMPerYr = dyn.rollbackSpeedMPerYr;
            }
        };
        if (workers && initialPaths >= 256) workers->parallelFor(int(initialPaths), refreshDip, 64);
        else refreshDip(0, int(initialPaths));
    }
}

} // namespace derivean::tectonics
