#include "ocean/fn/OceanInternal.hpp"

#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::ocean {

void initializePriorSaltMass(const OceanSolveInput& input, OceanWorkspace& ws,
                             bool hadPriorSalArray, bool hadSaltMassArray, bool hadPrevDepthArray) {
    const grid::IcoGrid& grid = input.grid;
    const size_t n = size_t(grid.cells);
    ws.priorSaltMassKg.assign(n, 0.0);
    ws.priorSalEff.assign(n, 0.0);
    ws.hasPriorSal = false;
    // If a caller explicitly cleared oceanSalinity on a previously solved state, treat as uninitialized.
    if (!hadPriorSalArray && hadPrevDepthArray) return;
    if (!hadPriorSalArray && !hadSaltMassArray) return;

    for (int32_t c : ws.wet) {
        const size_t i = size_t(c);
        const double vol = grid.area[i] * ws.cells[i].depth;
        double massKg = 0.0;
        if (hadSaltMassArray) {
            const double rawMass = std::max(0.0, ws.rawSaltMassKg[i]);
            if (hadPrevDepthArray && ws.rawPrevDepthM[i] > 0.0 && hadPriorSalArray) {
                const double lastSal = double(float(rawMass / (grid.area[i] * ws.rawPrevDepthM[i])));
                // Preserve authoritative prior salt mass across depth changes; honour manual oceanSalinity edits.
                if (std::abs(ws.priorSal[i] - lastSal) <= 1.0e-4 * std::max(1.0, lastSal))
                    massKg = rawMass;
                else
                    massKg = vol * ws.priorSal[i];
            } else if (hadPrevDepthArray) {
                massKg = (hadPriorSalArray && ws.priorSal[i] > 0.0) ? (vol * ws.priorSal[i]) : rawMass;
            } else {
                massKg = rawMass;
            }
        } else if (hadPrevDepthArray && ws.rawPrevDepthM[i] > 0.0 && hadPriorSalArray) {
            massKg = grid.area[i] * ws.rawPrevDepthM[i] * ws.priorSal[i];
        } else {
            massKg = vol * ws.priorSal[i];
        }
        ws.priorSaltMassKg[i] = massKg;
        ws.priorSalEff[i] = vol > 0.0 ? (massKg / vol) : 0.0;
        if (massKg > 0.0 || ws.priorSal[i] > 0.0) ws.hasPriorSal = true;
    }
}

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
            bSalt += ws.priorSaltMassKg[ci]; // authoritative conserved salt mass (kg), invariant under depth change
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
