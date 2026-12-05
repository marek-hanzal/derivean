#include "ocean/fn/OceanInternal.hpp"

#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::ocean {

void prepareBasinSalinityBudgets(const grid::IcoGrid& grid, OceanWorkspace& ws, double meanSal,
                                 double surfaceKelvin, double maxSst) {
    const size_t nBasins = size_t(ws.basinCount);
    ws.basinTargetSal.assign(nBasins, meanSal);
    ws.basinPriorSalt.assign(nBasins, 0.0);
    ws.basinSalLo.assign(nBasins, 0.0);
    ws.basinSalHi.assign(nBasins, 0.0);
    ws.basinDeepTemp.assign(nBasins, abyssalOceanKelvin(surfaceKelvin, maxSst, meanSal));
    if (meanSal <= 0.0 || nBasins == 0) return;

    std::vector<double> priorMean(nBasins, meanSal);
    double totalVol = 0.0, totalPriorSalt = 0.0;
    for (size_t b = 0; b < nBasins; ++b) {
        double bVol = 0.0, bSalt = 0.0;
        for (int32_t c : ws.basinWet[b]) {
            const size_t ci = size_t(c);
            const double vol = grid.area[ci] * ws.cells[ci].depth;
            bVol += vol;
            bSalt += vol * ws.priorSal[ci]; // 0.0 is an explicit valid salinity when ws.hasPriorSal is true
        }
        ws.basinPriorSalt[b] = ws.hasPriorSal ? bSalt : (bVol * meanSal);
        priorMean[b] = (ws.hasPriorSal && bVol > 0.0) ? (bSalt / bVol) : meanSal;
        totalVol += bVol;
        totalPriorSalt += ws.basinPriorSalt[b];
    }
    const double globalPrior = totalVol > 0.0 ? (totalPriorSalt / totalVol) : meanSal;
    const double scale = globalPrior > 1.0e-12 ? (meanSal / globalPrior) : 1.0;
    bool uniformPrior = !ws.hasPriorSal;
    if (!uniformPrior) {
        uniformPrior = true;
        for (size_t b = 0; b < nBasins; ++b)
            if (std::abs(priorMean[b] - globalPrior) > 1.0e-4 * std::max(1.0, globalPrior)) uniformPrior = false;
    }
    for (size_t b = 0; b < nBasins; ++b) {
        const double bm = (nBasins == 1 || uniformPrior) ? meanSal : std::clamp(priorMean[b] * scale, 0.0, 350.0);
        ws.basinTargetSal[b] = bm;
        ws.basinSalLo[b] = std::max(0.0, bm * 0.70);
        ws.basinSalHi[b] = std::min(350.0, bm * 1.26);
        ws.basinDeepTemp[b] = abyssalOceanKelvin(surfaceKelvin, maxSst, bm);
    }
}

void closeBasinSalinityMass(const grid::IcoGrid& grid, OceanWorkspace& ws, size_t basin,
                            double targetSalt, double sLo, double sHi) {
    const auto& bWet = ws.basinWet[basin];
    for (int iter = 0; iter < 8; ++iter) {
        double salSum = 0.0, freeVol = 0.0;
        for (int32_t c : bWet) salSum += grid.area[size_t(c)] * ws.cells[size_t(c)].depth * ws.sal[size_t(c)];
        const double deficit = targetSalt - salSum;
        if (std::abs(deficit) <= 1.0e-14 * std::max(1.0, targetSalt)) break;
        for (int32_t c : bWet)
            if (deficit > 0.0 ? (ws.sal[size_t(c)] < sHi) : (ws.sal[size_t(c)] > sLo))
                freeVol += grid.area[size_t(c)] * ws.cells[size_t(c)].depth;
        if (!(freeVol > 0.0)) break;
        const double dS = deficit / freeVol;
        for (int32_t c : bWet)
            if (deficit > 0.0 ? (ws.sal[size_t(c)] < sHi) : (ws.sal[size_t(c)] > sLo))
                ws.sal[size_t(c)] = std::clamp(ws.sal[size_t(c)] + dS, sLo, sHi);
    }
}

} // namespace derivean::ocean
