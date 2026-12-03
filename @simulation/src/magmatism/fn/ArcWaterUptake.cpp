#include "magmatism/fn/HeatPipesInternal.hpp"

#include "planet/type/Planet.hpp"

#include <algorithm>
#include <vector>

namespace derivean::magmatism {

double absorbArcSlabWater(planet::Planet& planet, std::span<const MeltSupply> arrival,
                          double fraction, std::vector<double>& arcWaterAbsorbed) {
    // Route slab-released arc water directly into ascending hydrous arc magmas
    // (Grove et al. 2012; Syracuse & Abers 2006) rather than bypassing them straight
    // to surfaceWater. Debit local standing water first; for emergent subaerial arcs
    // whose previous-step slab water ran off into the ocean during basin settling,
    // reclaim conservatively from marineCellM3 so both submarine and Andean arcs
    // receive their actual slab-supplied water while keeping surfaceWater exact.
    const int cells = planet.grid->cells;
    arcWaterAbsorbed.assign(std::size_t(cells), 0.0);
    if (!(planet.ocean.surfaceWater > 0.0)) return 0.0;

    double totalArcWaterAbsorbed = 0.0;
    const bool hasLocalMarine = !planet.ocean.marineCellM3.empty();
    const bool hasLocalFresh = !planet.hydrology.freshwaterCellM3.empty();
    double availSurface = planet.ocean.surfaceWater;
    static thread_local std::vector<double> arcShortfall;
    double totalShortfall = 0.0;
    if (hasLocalMarine) arcShortfall.assign(std::size_t(cells), 0.0);

    for (int i = 0; i < cells; ++i) {
        const double want = fraction * arrival[std::size_t(i)].arcDissolvedWaterM3;
        if (!(want > 0.0) || !(availSurface > 0.0)) continue;
        const double cappedWant = std::min(want, availSurface);
        double taken = cappedWant;
        if (hasLocalMarine) {
            const double localMarine = planet.ocean.marineCellM3[std::size_t(i)];
            const double localFresh = hasLocalFresh ? planet.hydrology.freshwaterCellM3[std::size_t(i)] : 0.0;
            taken = std::min(taken, localMarine + localFresh);
            if (taken > 0.0) {
                const double fromFresh = std::min(taken, localFresh);
                const double fromMarine = std::min(localMarine, taken - fromFresh);
                taken = fromFresh + fromMarine;
                if (fromFresh > 0.0) {
                    planet.hydrology.freshwaterCellM3[std::size_t(i)] -= fromFresh;
                    planet.hydrology.freshwaterVolume = std::max(0.0, planet.hydrology.freshwaterVolume - fromFresh);
                }
                if (fromMarine > 0.0) planet.ocean.marineCellM3[std::size_t(i)] -= fromMarine;
            }
            const double miss = cappedWant - taken;
            if (miss > 0.0) {
                arcShortfall[std::size_t(i)] = miss;
                totalShortfall += miss;
            }
        }
        if (taken > 0.0) {
            arcWaterAbsorbed[std::size_t(i)] = taken;
            availSurface -= taken;
            totalArcWaterAbsorbed += taken;
        }
    }

    if (hasLocalMarine && totalShortfall > 0.0 && availSurface > 0.0) {
        double totalMarine = 0.0;
        int largestCell = -1;
        double largestMarine = 0.0;
        for (int j = 0; j < cells; ++j) {
            const double m = planet.ocean.marineCellM3[std::size_t(j)];
            if (m > 0.0) {
                totalMarine += m;
                if (m > largestMarine) { largestMarine = m; largestCell = j; }
            }
        }
        const double reclaim = std::min({totalShortfall, availSurface, totalMarine});
        if (reclaim > 0.0 && largestCell >= 0) {
            const double marineScale = reclaim / totalMarine;
            double debited = 0.0;
            for (int j = 0; j < cells; ++j) {
                if (j == largestCell) continue;
                const double m = planet.ocean.marineCellM3[std::size_t(j)];
                if (m > 0.0) {
                    const double cut = std::min(m, m * marineScale);
                    planet.ocean.marineCellM3[std::size_t(j)] -= cut;
                    debited += cut;
                }
            }
            const double lastCut = std::min(planet.ocean.marineCellM3[std::size_t(largestCell)],
                                            std::max(0.0, reclaim - debited));
            planet.ocean.marineCellM3[std::size_t(largestCell)] -= lastCut;
            debited += lastCut;
            if (debited > 0.0) {
                const double creditScale = debited / totalShortfall;
                double credited = 0.0;
                int lastArc = -1;
                for (int i = 0; i < cells; ++i) {
                    const double miss = arcShortfall[std::size_t(i)];
                    if (miss > 0.0) {
                        const double add = miss * creditScale;
                        arcWaterAbsorbed[std::size_t(i)] += add;
                        credited += add;
                        lastArc = i;
                    }
                }
                if (lastArc >= 0) arcWaterAbsorbed[std::size_t(lastArc)] += (debited - credited);
                availSurface -= debited;
                totalArcWaterAbsorbed += debited;
            }
        }
    }
    planet.ocean.surfaceWater -= totalArcWaterAbsorbed;
    return totalArcWaterAbsorbed;
}

} // namespace derivean::magmatism
