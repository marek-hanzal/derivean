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
    ws.priorDissolvedKg.assign(n, 0.0);
    ws.priorEvaporiteKg.assign(n, 0.0);
    ws.priorSalEff.assign(n, 0.0);
    ws.hasPriorSal = false;
    // If a caller explicitly cleared oceanSalinity on a previously solved state, treat as uninitialized.
    if (!hadPriorSalArray && hadPrevDepthArray) return;
    if (!hadPriorSalArray && !hadSaltMassArray) return;

    // Preserve dormant evaporite salt mass on dry cells so temporary basin desiccation
    // conserves 100% of total salt and re-dissolves fully upon re-flooding (Campin et al. 2004).
    if (hadSaltMassArray) {
        for (size_t i = 0; i < n; ++i) {
            if (ws.cells[i].depth > 0.0) continue;
            const double dryMass = std::isfinite(ws.rawSaltMassKg[i]) ? std::max(0.0, ws.rawSaltMassKg[i]) : 0.0;
            ws.priorSaltMassKg[i] = dryMass;
            ws.priorEvaporiteKg[i] = dryMass;
            if (dryMass > 0.0) ws.hasPriorSal = true;
        }
    }

    for (int32_t c : ws.wet) {
        const size_t i = size_t(c);
        const double vol = grid.area[i] * ws.cells[i].depth;
        double massKg = 0.0;
        if (hadSaltMassArray) {
            const double rawMass = std::isfinite(ws.rawSaltMassKg[i]) ? std::max(0.0, ws.rawSaltMassKg[i]) : 0.0;
            if (hadPrevDepthArray && ws.rawPrevDepthM[i] > 0.0 && hadPriorSalArray) {
                const double lastSal = double(float(std::min(350.0, rawMass / (grid.area[i] * ws.rawPrevDepthM[i]))));
                // Preserve authoritative prior salt mass (dissolved + crystallized) across depth changes;
                // honour explicit manual edits to oceanSalinity.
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
        const double maxDissolvedKg = 350.0 * vol;
        ws.priorSaltMassKg[i] = massKg;
        ws.priorDissolvedKg[i] = std::min(massKg, maxDissolvedKg);
        ws.priorEvaporiteKg[i] = std::max(0.0, massKg - maxDissolvedKg);
        ws.priorSalEff[i] = vol > 0.0 ? (ws.priorDissolvedKg[i] / vol) : 0.0;
        if (massKg > 0.0 || ws.priorSal[i] > 0.0) ws.hasPriorSal = true;
    }
}

void prepareBasinSalinityBudgets(const grid::IcoGrid& grid, OceanWorkspace& ws, double meanSal,
                                 double surfaceKelvin, double maxSst, bool finiteSalt, double ledgerSaltKg) {
    const size_t nBasins = size_t(ws.basinCount);
    const size_t n = size_t(grid.cells);
    ws.basinTargetSal.assign(nBasins, meanSal);
    ws.basinPriorSalt.assign(nBasins, 0.0);
    ws.basinPriorDissolved.assign(nBasins, 0.0);
    ws.basinTargetDissolved.assign(nBasins, 0.0);
    ws.basinSalLo.assign(nBasins, 0.0);
    ws.basinSalHi.assign(nBasins, 0.0);
    ws.basinDeepTemp.assign(nBasins, abyssalOceanKelvin(surfaceKelvin, maxSst, meanSal));
    if (nBasins == 0) return;

    double dryPriorSalt = 0.0;
    if (ws.hasPriorSal) {
        for (size_t i = 0; i < n; ++i) {
            if (ws.cells[i].depth <= 0.0) dryPriorSalt += ws.priorSaltMassKg[i];
        }
    }

    std::vector<double> bVols(nBasins, 0.0);
    double totalVol = 0.0, totalWetPriorSalt = 0.0;
    for (size_t b = 0; b < nBasins; ++b) {
        double bVol = 0.0, bSalt = 0.0, bDiss = 0.0;
        for (int32_t c : ws.basinWet[b]) {
            const size_t ci = size_t(c);
            const double vol = grid.area[ci] * ws.cells[ci].depth;
            bVol += vol;
            bSalt += ws.priorSaltMassKg[ci]; // authoritative conserved salt mass (kg), invariant under depth change
            bDiss += ws.priorDissolvedKg[ci];
        }
        bVols[b] = bVol;
        ws.basinPriorSalt[b] = ws.hasPriorSal ? bSalt : (bVol * meanSal);
        ws.basinPriorDissolved[b] = ws.hasPriorSal ? bDiss : std::min(bVol * meanSal, 350.0 * bVol);
        totalVol += bVol;
        totalWetPriorSalt += ws.basinPriorSalt[b];
    }

    if (!ws.hasPriorSal) {
        const double globalSal = (ledgerSaltKg >= 0.0 && totalVol > 0.0) ? (ledgerSaltKg / totalVol) : meanSal;
        const double clampedMean = std::clamp(globalSal, 0.0, 350.0);
        for (size_t b = 0; b < nBasins; ++b) {
            const double targetTotal = std::max(0.0, globalSal) * bVols[b];
            ws.basinPriorSalt[b] = targetTotal;
            ws.basinTargetDissolved[b] = std::min(targetTotal, 350.0 * bVols[b]);
            if (targetTotal > 350.0 * bVols[b] && bVols[b] > 0.0) {
                const double excessPerM3 = (targetTotal - 350.0 * bVols[b]) / bVols[b];
                for (int32_t c : ws.basinWet[b]) {
                    const size_t ci = size_t(c);
                    ws.priorEvaporiteKg[ci] += excessPerM3 * grid.area[ci] * ws.cells[ci].depth;
                }
            }
            ws.basinTargetSal[b] = clampedMean;
            ws.basinSalLo[b] = std::max(0.0, clampedMean * 0.70);
            ws.basinSalHi[b] = std::min(350.0, clampedMean * 1.26);
            ws.basinDeepTemp[b] = abyssalOceanKelvin(surfaceKelvin, maxSst, clampedMean);
        }
        return;
    }

    // Reconcile global geological salt ledger against ALL spatial cells (wet + dormant dry evaporite)
    // so geological sources enter wet basins on dt > 0 while dried basins' salt is never double-counted
    // into remaining wet basins on dt == 0 (Campin et al. 2004, §2).
    const double allCellSaltMassKg = dryPriorSalt + totalWetPriorSalt;
    double deltaSaltKg = 0.0;
    if (ledgerSaltKg >= 0.0) {
        deltaSaltKg = ledgerSaltKg - allCellSaltMassKg;
    } else if (!finiteSalt) {
        if (meanSal <= 0.0) {
            for (size_t b = 0; b < nBasins; ++b) {
                ws.basinTargetSal[b] = 0.0;
                ws.basinTargetDissolved[b] = 0.0;
                for (int32_t c : ws.basinWet[b]) ws.priorEvaporiteKg[size_t(c)] = 0.0;
            }
            return;
        }
        deltaSaltKg = meanSal * totalVol - allCellSaltMassKg;
    }
    if (std::abs(deltaSaltKg) <= 1.0e-12 * std::max(1.0, allCellSaltMassKg)) deltaSaltKg = 0.0;

    for (size_t b = 0; b < nBasins; ++b) {
        const double bVol = bVols[b];
        double share = 0.0;
        if (deltaSaltKg > 0.0) share = totalVol > 0.0 ? (bVol / totalVol) : 0.0;
        else if (deltaSaltKg < 0.0) share = totalWetPriorSalt > 0.0 ? (ws.basinPriorSalt[b] / totalWetPriorSalt) : 0.0;
        const double deltaB = deltaSaltKg * share;
        const double maxDiss = 350.0 * bVol;
        double targetDiss = ws.basinPriorDissolved[b];
        if (deltaB > 0.0) {
            const double addDiss = std::min(deltaB, std::max(0.0, maxDiss - targetDiss));
            targetDiss += addDiss;
            const double addEvap = deltaB - addDiss;
            if (addEvap > 0.0 && bVol > 0.0) {
                const double perM3 = addEvap / bVol;
                for (int32_t c : ws.basinWet[b]) {
                    const size_t ci = size_t(c);
                    ws.priorEvaporiteKg[ci] += perM3 * grid.area[ci] * ws.cells[ci].depth;
                }
            }
        } else if (deltaB < 0.0) {
            double rem = -deltaB;
            const double takeDiss = std::min(rem, targetDiss);
            targetDiss -= takeDiss;
            rem -= takeDiss;
            const double bEvap = std::max(0.0, ws.basinPriorSalt[b] - ws.basinPriorDissolved[b]);
            if (rem > 0.0 && bEvap > 0.0) {
                const double keepFrac = std::max(0.0, 1.0 - rem / bEvap);
                for (int32_t c : ws.basinWet[b]) ws.priorEvaporiteKg[size_t(c)] *= keepFrac;
            }
        }
        ws.basinTargetDissolved[b] = targetDiss;
        const double bm = bVol > 0.0 ? std::clamp(targetDiss / bVol, 0.0, 350.0) : 0.0;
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
