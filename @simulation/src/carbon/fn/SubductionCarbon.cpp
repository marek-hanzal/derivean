#include "carbon/fn/Carbon.hpp"
#include "carbon/fn/CarbonInternal.hpp"
#include "carbon/fn/CarbonWeathering.hpp"

#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "tectonics/fn/SlabPath.hpp"

#include <algorithm>
#include <vector>

namespace derivean::carbon {

void commitReactiveSeafloorCellStocks(CarbonContext& ctx, const CarbonWeatheringCache& cache,
                                      std::span<const double> marineStocks) {
    auto& carbon = ctx.carbon;
    const size_t nCells = size_t(cache.gridCells);
    if (nCells == 0) return;
    // Preserve dormant rock stock on temporarily emerged dry cells; only submerged marineCells
    // are overwritten from the active marine weathering step so re-flooded basalt retains its Ca.
    if (carbon.reactiveSeafloorCaCellMol.size() != nCells)
        carbon.reactiveSeafloorCaCellMol.assign(nCells, 0.0);
    for (size_t i = 0; i < cache.marineCells.size() && i < marineStocks.size(); ++i)
        carbon.reactiveSeafloorCaCellMol[size_t(cache.marineCells[i].cell)] = marineStocks[i];

    const bool hasBasalt = ctx.grid && ctx.crust.basalt.size() == nCells;
    double totalCellStock = 0.0;
    for (size_t c = 0; c < nCells; ++c) {
        double s = std::max(0.0, carbon.reactiveSeafloorCaCellMol[c]);
        if (hasBasalt) {
            const double maxCellCa = std::min(ctx.crust.basalt[c], ctx.grid->area[c] * SeafloorReactionDepthM)
                * MaficCaMolM3 * SeafloorAlterationEfficiency;
            s = std::min(s, std::max(0.0, maxCellCa));
        }
        carbon.reactiveSeafloorCaCellMol[c] = s;
        totalCellStock += s;
    }
    const double maxSil = std::max(0.0, carbon.silicateCalciumMol);
    if (totalCellStock > maxSil && totalCellStock > 0.0) {
        const double capScale = maxSil / totalCellStock;
        totalCellStock = 0.0;
        for (double& s : carbon.reactiveSeafloorCaCellMol) { s *= capScale; totalCellStock += s; }
    }
    carbon.reactiveSeafloorCaMol = totalCellStock;
}

double debitSubductedReactiveCa(std::vector<double>& cellStocks, double sinkFrac,
                                std::span<const double> localSubductionWeight) {
    const double frac = std::clamp(sinkFrac, 0.0, 1.0);
    double totalBefore = 0.0;
    for (double& s : cellStocks) { s = std::max(0.0, s); totalBefore += s; }
    if (!(totalBefore > 0.0) || !(frac > 0.0)) return totalBefore;
    if (localSubductionWeight.size() != cellStocks.size()) {
        double totalAfter = 0.0;
        for (double& s : cellStocks) { s *= (1.0 - frac); totalAfter += s; }
        return totalAfter;
    }
    // Debit reactive basalt Ca strictly on locally subducting/convergent cells (weight > 0),
    // leaving remote passive seafloor cells untouched.
    double targetDebit = totalBefore * frac;
    for (int pass = 0; pass < 8 && targetDebit > 1.0e-15 * totalBefore; ++pass) {
        double wStock = 0.0;
        for (size_t i = 0; i < cellStocks.size(); ++i)
            if (localSubductionWeight[i] > 0.0 && cellStocks[i] > 0.0)
                wStock += localSubductionWeight[i] * cellStocks[i];
        if (!(wStock > 0.0)) break;
        double debited = 0.0;
        for (size_t i = 0; i < cellStocks.size(); ++i) {
            if (!(localSubductionWeight[i] > 0.0) || !(cellStocks[i] > 0.0)) continue;
            const double share = (localSubductionWeight[i] * cellStocks[i]) / wStock;
            const double take = std::min(cellStocks[i], targetDebit * share);
            cellStocks[i] -= take;
            debited += take;
        }
        if (!(debited > 0.0)) break;
        targetDebit -= debited;
    }
    double totalAfter = 0.0;
    for (double s : cellStocks) totalAfter += s;
    return totalAfter;
}

void stepSlabCarbon(CarbonContext& ctx, double sinkingFraction, double drainedFraction,
                    double arcDissolvedMol, bool useFallbackReturn) {
    auto& carbon = ctx.carbon;
    const double sinkFrac = std::clamp(sinkingFraction, 0.0, 1.0);
    const double drained = carbon.slabMol * drainedFraction;
    const double sinking = carbon.carbonateMol * sinkFrac;
    carbon.carbonateMol -= sinking;
    carbon.slabMol += sinking - drained;
    // Subducting oceanic crust recycles its uncarbonated upper-basalt reactive Ca back into
    // the bulk interior silicate pool (subset of silicateCalciumMol; zero bulk Ca change).
    if (!carbon.reactiveSeafloorCaCellMol.empty()) {
        const size_t n = carbon.reactiveSeafloorCaCellMol.size();
        std::vector<double> localWeights(n, 0.0);
        bool hasLocalWeight = false;
        for (const auto& contact : ctx.tectonics.underthrust) {
            if (contact.donor >= 0 && size_t(contact.donor) < n) {
                const double w = std::max(1.0, tectonics::slabPathInventory(contact.path).basalt);
                localWeights[size_t(contact.donor)] += w;
                hasLocalWeight = true;
            }
        }
        if (ctx.tectonics.slabBasalt.size() == n) {
            for (size_t i = 0; i < n; ++i) {
                double sb = 0.0;
                for (double v : ctx.tectonics.slabBasalt[i]) sb += std::max(0.0, v);
                if (sb > 0.0) { localWeights[i] += sb; hasLocalWeight = true; }
            }
        }
        if (!hasLocalWeight && ctx.grid && ctx.lid.divergence.size() == n) {
            for (size_t i = 0; i < n; ++i) {
                const double conv = std::max(0.0, -double(ctx.lid.divergence[i])) * ctx.grid->area[i];
                if (conv > 0.0) { localWeights[i] = conv; hasLocalWeight = true; }
            }
        }
        carbon.reactiveSeafloorCaMol = hasLocalWeight
            ? debitSubductedReactiveCa(carbon.reactiveSeafloorCaCellMol, sinkFrac, localWeights)
            : debitSubductedReactiveCa(carbon.reactiveSeafloorCaCellMol, sinkFrac);
    } else {
        carbon.reactiveSeafloorCaMol *= 1.0 - sinkFrac;
    }
    // When P-T slab-fluid carbonate dissolution (Lan et al. 2023) runs along SlabPath,
    // arcDissolvedMol degasses directly to the atmosphere while undissolved carbonate
    // in slabMol returns to the deep mantle (Kelemen & Manning 2015, credits/ctx.md).
    const double fallbackReleased = useFallbackReturn ? drained * 0.5 : 0.0;
    const double dissolved = std::max(0.0, arcDissolvedMol);
    carbon.silicateCalciumMol += drained + dissolved;
    carbon.mantleMol += drained - fallbackReleased;
    const double totalReleased = dissolved + fallbackReleased;
    if (totalReleased > 0.0) addAtmosphericCarbon(ctx, totalReleased);
}

void applySubductionCarbon(const tectonics::SlabCarbonLedger& ledger, const tectonics::SubductionCarbonStep& step) {
    applySubductionCarbon(ledger, step, {});
}

void applySubductionCarbon(const tectonics::SlabCarbonLedger& ledger, const tectonics::SubductionCarbonStep& step,
                           std::span<const double> localSubductionWeight) {
    if (!ledger.carbonateMol || !ledger.slabMol || !ledger.mantleMol
        || !ledger.reactiveSeafloorCaMol || !ledger.silicateCalciumMol) return;
    *ledger.carbonateMol -= step.shallowRemovedMol;
    const double sinkFrac = std::clamp(step.sinkingFraction, 0.0, 1.0);
    const double drained = (*ledger.slabMol) * step.drainedFraction;
    const double sinking = (*ledger.carbonateMol) * sinkFrac;
    *ledger.carbonateMol -= sinking;
    *ledger.slabMol += sinking - drained;
    if (ledger.reactiveSeafloorCaCellMol && !ledger.reactiveSeafloorCaCellMol->empty()) {
        *ledger.reactiveSeafloorCaMol = debitSubductedReactiveCa(
            *ledger.reactiveSeafloorCaCellMol, sinkFrac, localSubductionWeight);
    } else {
        *ledger.reactiveSeafloorCaMol *= 1.0 - sinkFrac;
    }
    const double fallbackReleased = step.useFallbackReturn ? drained * 0.5 : 0.0;
    const double dissolved = std::max(0.0, step.arcDissolvedMol);
    *ledger.silicateCalciumMol += drained + dissolved + step.detachedMol;
    *ledger.mantleMol += drained - fallbackReleased + step.detachedMol;
    *ledger.carbonateMol += step.reattachedMol;
    *ledger.slabMol += step.arrivingMol;
    const double totalReleased = dissolved + fallbackReleased;
    if (!(totalReleased > 0.0)) return;
    if (ledger.deferredOutgasMol) { *ledger.deferredOutgasMol += totalReleased; return; }
    if (!ledger.co2Bar || !ledger.surfacePressurePa || !ledger.boilingKelvin) return;
    *ledger.co2Bar += totalReleased / CarbonMolPerBar;
    const auto b = radiation::surfaceBoilingPoint({(*ledger.co2Bar) * CarbonPaPerBar, ledger.oxygenBar * CarbonPaPerBar},
        ledger.vaporWaterM3 * (physics::LiquidEquivalentDensity / CarbonPlanetArea));
    *ledger.surfacePressurePa = b.surfacePressurePa; *ledger.boilingKelvin = b.boilingKelvin;
}

} // namespace derivean::carbon
