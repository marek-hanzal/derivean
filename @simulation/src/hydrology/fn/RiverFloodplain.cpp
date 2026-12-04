#include "hydrology/fn/RiversInternal.hpp"

#include "planet/type/Planet.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustCut.hpp"

#include <algorithm>
#include <array>

namespace derivean::hydrology::detail {

void depositRiverLoad(planet::Planet& planet, RiverWorkspace& ws, size_t i, int32_t below,
                      double laidFelsic, double laidBasalt, tectonics::SurfaceExchange* transfers) {
    const grid::IcoGrid& grid = *planet.grid;
    const auto placeLocal = [&](double f, double b, double vol) {
        const double priorF = planet.crust.sediment[i], priorB = planet.crust.basaltSediment[i];
        planet.crust.sediment[i] = priorF + f;
        planet.crust.basaltSediment[i] = priorB + b;
        if (transfers) {
            transfers->depositedM3[0] += planet.crust.sediment[i] - priorF;
            transfers->depositedM3[1] += planet.crust.basaltSediment[i] - priorB;
        }
        planet.ledger.deposited += vol;
    };
    // If an endorheic land sink (below < 0, non-marine) receives more sediment in one step than
    // fits in a single basin floor cell, progressively fill {i} and its adjacent lower neighbors
    // to a common horizontal alluvial plain level H, buffered in sinkRingSpill for order invariance.
    const double laidVol = tectonics::sedimentVolume(laidFelsic, laidBasalt);
    const double sinkCapVol = 300.0 * grid.area[i];
    if (below < 0 && ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i) <= planet.topography.elevation[i] && grid.degree[i] > 0
        && laidVol > sinkCapVol && laidVol > 0.0) {
        const uint8_t deg = grid.degree[i];
        struct PoolCell {
            double elev{};
            double area{};
            int8_t slot{}; // -1 = sink cell i, 0..deg-1 = neighbor index
        };
        std::array<PoolCell, 7> cells{};
        cells[0] = {double(planet.topography.elevation[i]), grid.area[i], -1};
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[i][k]);
            cells[size_t(k) + 1] = {double(planet.topography.elevation[nb]), grid.area[nb], int8_t(k)};
        }
        const size_t count = size_t(deg) + 1;
        std::sort(cells.begin(), cells.begin() + count, [](const PoolCell& a, const PoolCell& b) {
            return a.elev < b.elev || (a.elev == b.elev && a.slot < b.slot);
        });
        double level = cells[0].elev;
        double poolArea = cells[0].area;
        double remVol = laidVol;
        for (size_t idx = 1; idx < count; ++idx) {
            if (cells[idx].elev > level) {
                const double need = poolArea * (cells[idx].elev - level);
                if (remVol <= need) {
                    level += remVol / poolArea;
                    remVol = 0.0;
                    break;
                }
                remVol -= need;
                level = cells[idx].elev;
            }
            poolArea += cells[idx].area;
        }
        if (remVol > 0.0) level += remVol / poolArea;

        std::array<double, 6> nbVol{};
        double spillVol = 0.0;
        for (uint8_t k = 0; k < deg; ++k) {
            const size_t nb = size_t(grid.neighbors[i][k]);
            const double roomM = level - double(planet.topography.elevation[nb]);
            if (roomM > 0.0) {
                nbVol[k] = grid.area[nb] * roomM;
                spillVol += nbVol[k];
            }
        }
        if (spillVol > 0.0) {
            const double spillShare = std::min(1.0, spillVol / laidVol);
            const double spillF = laidFelsic * spillShare, spillB = laidBasalt * spillShare;
            placeLocal(laidFelsic - spillF, laidBasalt - spillB, laidVol);
            int lastIdx = -1;
            for (uint8_t k = 0; k < deg; ++k)
                if (nbVol[k] > 0.0) lastIdx = int(k);
            double remF = spillF, remB = spillB;
            for (uint8_t k = 0; k < deg; ++k) {
                if (!(nbVol[k] > 0.0)) continue;
                const size_t nb = size_t(grid.neighbors[i][k]);
                const bool isLast = int(k) == lastIdx;
                const double share = nbVol[k] / spillVol;
                const double addF = std::max(0.0, isLast ? remF : spillF * share);
                const double addB = std::max(0.0, isLast ? remB : spillB * share);
                remF -= addF;
                remB -= addB;
                if (ws.sinkRingSpill[nb].felsic == 0.0 && ws.sinkRingSpill[nb].basalt == 0.0
                    && (addF > 0.0 || addB > 0.0))
                    ws.dirtySpillCells.push_back(uint32_t(nb));
                ws.sinkRingSpill[nb].felsic += addF;
                ws.sinkRingSpill[nb].basalt += addB;
            }
            return;
        }
    }
    placeLocal(laidFelsic, laidBasalt, laidVol);
}

void flushSinkRingSpill(planet::Planet& planet, RiverWorkspace& ws, std::span<tectonics::SurfaceExchange> exchange) {
    for (uint32_t idx : ws.dirtySpillCells) {
        const size_t i = size_t(idx);
        const auto sp = ws.sinkRingSpill[i];
        ws.sinkRingSpill[i] = {};
        if (sp.felsic <= 0.0 && sp.basalt <= 0.0) continue;
        const double pF = planet.crust.sediment[i], pB = planet.crust.basaltSediment[i];
        planet.crust.sediment[i] = pF + sp.felsic;
        planet.crust.basaltSediment[i] = pB + sp.basalt;
        if (!exchange.empty()) {
            exchange[i].depositedM3[0] += planet.crust.sediment[i] - pF;
            exchange[i].depositedM3[1] += planet.crust.basaltSediment[i] - pB;
        }
    }
}

} // namespace derivean::hydrology::detail
