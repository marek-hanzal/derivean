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
                                std::span<const double> localSubductedFraction) {
    const double frac = std::clamp(sinkFrac, 0.0, 1.0);
    double totalAfter = 0.0;
    if (localSubductedFraction.size() == cellStocks.size()) {
        // Debit each subducting cell strictly by its own local subducted basalt fraction in [0, 1],
        // independent of remote cells' reactive Ca stocks or global carbonate sinking fraction
        // (Krissansen-Totton et al. 2018, SI S3-S4).
        for (size_t i = 0; i < cellStocks.size(); ++i) {
            const double s = std::max(0.0, cellStocks[i]);
            const double localFrac = std::clamp(localSubductedFraction[i], 0.0, 1.0);
            cellStocks[i] = s * (1.0 - localFrac);
            totalAfter += cellStocks[i];
        }
        return totalAfter;
    }
    for (double& s : cellStocks) {
        s = std::max(0.0, s) * (1.0 - frac);
        totalAfter += s;
    }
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
        std::vector<double> subductedBasalt(n, 0.0);
        bool hasLocalSubduction = false;
        for (const auto& contact : ctx.tectonics.underthrust) {
            if (contact.donor >= 0 && size_t(contact.donor) < n) {
                const double w = tectonics::slabPathInventory(contact.path).basalt;
                if (w > 0.0) { subductedBasalt[size_t(contact.donor)] += w; hasLocalSubduction = true; }
            }
        }
        if (ctx.tectonics.slabBasalt.size() == n) {
            for (size_t i = 0; i < n; ++i) {
                double sb = 0.0;
                for (double v : ctx.tectonics.slabBasalt[i]) sb += std::max(0.0, v);
                if (sb > 0.0) { subductedBasalt[i] += sb; hasLocalSubduction = true; }
            }
        }
        std::vector<double> localFractions(n, 0.0);
        if (hasLocalSubduction) {
            const bool hasCrustBasalt = ctx.crust.basalt.size() == n;
            for (size_t i = 0; i < n; ++i) {
                if (!(subductedBasalt[i] > 0.0)) continue;
                const double remBasalt = hasCrustBasalt ? std::max(0.0, ctx.crust.basalt[i]) : 0.0;
                localFractions[i] = remBasalt > 0.0
                    ? std::clamp(subductedBasalt[i] / (remBasalt + subductedBasalt[i]), 0.0, 1.0) : sinkFrac;
            }
        } else if (ctx.grid && ctx.lid.divergence.size() == n) {
            for (size_t i = 0; i < n; ++i) {
                if (ctx.lid.divergence[i] < 0.0f) { localFractions[i] = sinkFrac; hasLocalSubduction = true; }
            }
        }
        carbon.reactiveSeafloorCaMol = hasLocalSubduction
            ? debitSubductedReactiveCa(carbon.reactiveSeafloorCaCellMol, sinkFrac, localFractions)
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
                           std::span<const double> localSubductedFraction) {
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
            *ledger.reactiveSeafloorCaCellMol, sinkFrac, localSubductedFraction);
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
