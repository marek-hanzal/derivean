#include "tectonics/fn/SubductionInternal.hpp"

#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace derivean::tectonics {

bool collectAndBoundStagedJobs(const SubductionContext& scx, std::size_t initialPaths, std::span<double> edgeFlux,
                               SubductionScratch& sc, SubductionTotals& totals, double& initialCarbonate) {
    const int n = scx.grid->cells;
    auto& paths = scx.tectonics.underthrust;
    auto& slabPullMass = scx.tectonics.slabPullMass;
    sc.allStaged.clear();
    std::size_t stagedCount = 0;
    for (const auto& out : sc.blockOuts) stagedCount += out.staged.size();
    sc.allStaged.reserve(stagedCount);
    bool anyArcEvents = false;

    for (auto& out : sc.blockOuts) {
        totals.sinkingFelsic += out.sinkingFelsic;
        totals.recycledBasalt += out.recycledBasalt;
        totals.sinkingWater += out.sinkingWater;
        totals.remainingWater += out.remainingWater;
        totals.returnedWater += out.returnedWater;
        totals.retainedWater += out.retainedWater;
        totals.remainingLid += out.remainingLid;
        totals.surfaceArea += out.surfaceArea;
        totals.sunkMaficHost += out.sunkMaficHost;
        totals.shallowCarbon += out.shallowCarbon;
        for (const auto& fd : out.fluxDeducts) {
            const double ef = edgeFlux[std::size_t(fd.edgeIndex)];
            if (ef != 0.0) {
                const double efSign = ef > 0.0 ? 1.0 : -1.0;
                edgeFlux[std::size_t(fd.edgeIndex)] = ef - efSign * std::min(std::abs(ef), fd.swept);
            }
        }
        for (const auto& [cell, f] : out.accreted) scx.crust.felsic[std::size_t(cell)] += f;
        for (const auto& [cell, bs] : out.accretedBasaltSed) scx.crust.basaltSediment[std::size_t(cell)] += bs;
        for (const auto& pi : out.pullInits) {
            if (slabPullMass.empty()) slabPullMass.resize(std::size_t(n));
            slabPullMass[std::size_t(pi.cell)][pi.side] += pi.mass;
        }
        if (!out.arcEvents.empty()) anyArcEvents = true;
        for (auto& job : out.staged) {
            int& slot = sc.pathSlot[std::size_t(job.edgeIndex)];
            if (slot < 0) {
                slot = int(paths.size());
                paths.push_back({job.cell, job.edgeIndex, {}});
            } else if (paths[std::size_t(slot)].donor != job.cell) {
                throw std::logic_error("duplicate staged subduction donor on one edge");
            }
            paths[std::size_t(slot)].path.dipRad = job.dipRad;
            paths[std::size_t(slot)].path.rollbackPropensity = job.rollbackPropensity;
            paths[std::size_t(slot)].path.rollbackSpeedMPerYr = job.rollbackSpeedMPerYr;
            if (std::size_t(slot) < initialPaths) sc.slotFedDepth[std::size_t(slot)] = job.depth;
            job.slot = slot;
            sc.allStaged.push_back(job);
        }
    }

    // Commit Phase 1 bound-water withdrawals before Phase 2 reattaches exhumed slab
    // water to crust.alteredCrust, so exhaustion rounding never inspects post-return stock.
    releaseBoundWater(scx.crust.alteredCrust, scx.water, totals.sinkingWater, CrustWaterDestination::Slab);

    // Explicitly bound shallow-slab carbonate against available surface carbonateMol before
    // Phase 2 stages parcels into underthrust paths, eliminating any silent conservation clamp.
    initialCarbonate = scx.slabCarbon.carbonateMol ? *scx.slabCarbon.carbonateMol : 0.0;
    if (totals.shallowCarbon > initialCarbonate && totals.shallowCarbon > 0.0) {
        const double scale = initialCarbonate / totals.shallowCarbon;
        totals.shallowCarbon = 0.0;
        for (auto& job : sc.allStaged) {
            job.intake.material.carbonateMol *= scale;
            totals.shallowCarbon += job.intake.material.carbonateMol;
        }
        if (totals.shallowCarbon > initialCarbonate) totals.shallowCarbon = initialCarbonate;
    }
    return anyArcEvents;
}

} // namespace derivean::tectonics
