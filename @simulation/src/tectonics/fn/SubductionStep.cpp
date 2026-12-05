#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/SubductionInternal.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "petrology/constant/Crust.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace derivean::tectonics {

void SubductionScratchDeleter::operator()(SubductionScratch* s) const noexcept {
    delete s;
}

SubductionScratchPtr makeSubductionScratch() {
    return SubductionScratchPtr(new SubductionScratch());
}

void subductCrustInto(const SubductionContext& scx, double dtYears, std::vector<ArcSupply>& arcSupply,
                      core::Workers* workers,
                      std::span<const double> compression, std::span<const uint8_t> openedCells,
                      std::span<double> edgeFlux, std::span<const double> localizedClosing,
                      std::vector<double>* edgeSlipAccumM,
                      SubductionScratch* externalScratch,
                      std::span<const ColumnLoad> cachedColumnLoads,
                      bool finalizePaths,
                      std::span<const double> precomputedEdgeClosing,
                      bool isFirstSubstep,
                      bool accumulateArc,
                      std::vector<MegathrustRupture>* outRuptures) {
    const grid::IcoGrid& grid = *scx.grid;
    const int n = grid.cells;
    if ((!compression.empty() && compression.size() != grid.edges.size()) ||
        (!openedCells.empty() && openedCells.size() != std::size_t(n)) ||
        (!edgeFlux.empty() && edgeFlux.size() != grid.edges.size()) ||
        (!localizedClosing.empty() && localizedClosing.size() != grid.edges.size()) ||
        (!precomputedEdgeClosing.empty() && precomputedEdgeClosing.size() != grid.edges.size()))
        throw std::invalid_argument("subduction fields do not match the grid");
    if (!accumulateArc || arcSupply.size() != std::size_t(n)) arcSupply.assign(std::size_t(n), ArcSupply{});
    if (dtYears <= 0.0) return;

    SubductionScratch localScratch;
    SubductionScratch& sc = externalScratch ? *externalScratch : localScratch;
    const bool hasLid = !scx.lid.solidLid.empty();
    if (!scx.crust.alteredCrust.empty() && scx.tectonics.slabWater.empty())
        scx.tectonics.slabWater.resize(n);

    profile::StepProfile* prof = profile::activeProfile();
    auto subClock = prof ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
    const auto markSub = [&](std::atomic<uint64_t>* field) {
        if (!prof) return;
        const auto now = std::chrono::steady_clock::now();
        const auto us = std::chrono::duration_cast<std::chrono::microseconds>(now - subClock).count();
        field->fetch_add(uint64_t(us > 0 ? us : 0), std::memory_order_relaxed);
        subClock = now;
    };

    bool anyDisconnectedCell = false;
    double maficHost = 0.0;
    prepareSubductionColumns(scx, openedCells, cachedColumnLoads, workers, sc, anyDisconnectedCell, maficHost);
    const double drained = -core::exact::expm1(-dtYears / DeepSlabResidenceYears);
    const double carbonateBefore = scx.slabCarbon.carbonateMol ? *scx.slabCarbon.carbonateMol : 0.0;
    const double carbonatePerMafic = maficHost > 0.0 ? carbonateBefore / maficHost : 0.0;

    SubductionTotals totals{};
    buildTrenchShadowMap(scx, compression, openedCells, anyDisconnectedCell, workers, sc, totals);

    const std::size_t initialPaths = scx.tectonics.underthrust.size();
    const bool hasMantleSamples = scx.mantleCellSamples.size() == std::size_t(n)
        && scx.mantle.basis != nullptr;
    const SubductionIntakeContext ctx{
        .dtYears = dtYears,
        .drained = drained,
        .carbonatePerMafic = carbonatePerMafic,
        .hasLid = hasLid,
        .hasSlabPull = !scx.tectonics.slabPullMass.empty(),
        .hasSlabWater = !scx.tectonics.slabWater.empty(),
        .hasAltered = !scx.crust.alteredCrust.empty(),
        .hasCompression = !compression.empty(),
        .hasEdgeFlux = !edgeFlux.empty(),
        .hasEdgeClosing = !precomputedEdgeClosing.empty(),
        .hasFaultSlip = scx.tectonics.faultPlasticSlipM.size() == std::size_t(n),
        .hasVel = scx.lid.velocity.size() == std::size_t(n),
        .hasMantleTemp = scx.mantleTemp.size() == std::size_t(n),
        .hasMantleSamples = hasMantleSamples,
        .mantleCache = hasMantleSamples ? mantle::prepareMantleSampleCache(scx.mantle) : mantle::MantleSampleCache{},
        .compression = compression,
        .openedCells = openedCells,
        .localizedClosing = localizedClosing,
        .precomputedEdgeClosing = precomputedEdgeClosing,
    };
    refreshSlabPathDynamics(scx, ctx, initialPaths, isFirstSubstep, workers, sc);
    markSub(prof ? &prof->subPrepUs : nullptr);

    runSubductionIntakePhase(scx, ctx, workers, sc);
    markSub(prof ? &prof->subPhase1Us : nullptr);

    double initialCarbonate = 0.0;
    const bool anyArcEvents = collectAndBoundStagedJobs(scx, initialPaths, edgeFlux, sc, totals, initialCarbonate);
    runSubductionAdvancePhase(scx, dtYears, workers, sc);
    runSubductionStalledPhase(scx, dtYears, initialPaths, ctx.hasCompression, finalizePaths, compression, workers, sc);
    markSub(prof ? &prof->subPhase2Us : nullptr);

    applyStalledRetractions(scx, initialPaths, hasLid, sc, totals);
    deliverStagedSlabsAndFinalize(scx, dtYears, drained, ctx.hasCompression, ctx.hasSlabWater,
                                  finalizePaths, anyArcEvents, arcSupply, workers, sc, totals);

    scx.interiorFelsic += totals.sinkingFelsic;
    scx.interiorBasalt += totals.recycledBasalt;
    releaseSlabWater(scx.tectonics, scx.water, totals.remainingWater, totals.returnedWater, totals.retainedWater,
                     totals.reattachedWater, totals.magmaticSedimentWater);
    if (!scx.ocean.marineCellM3.empty() && !sc.touchedArcCells.empty()) {
        for (int32_t cell : sc.touchedArcCells) {
            const double w = sc.stepArcWater[std::size_t(cell)];
            sc.stepArcWater[std::size_t(cell)] = 0.0;
            ocean::placeSurfaceWater(scx.ocean, scx.freshwaterCellM3, scx.freshwaterVolume, std::size_t(cell), w);
        }
    }

    const double remainingCarbonate = carbonateBefore - totals.shallowCarbon;
    const double directCarbon = maficHost > 0.0
        ? std::min(remainingCarbonate, initialCarbonate * (totals.sunkMaficHost / maficHost)) : 0.0;
    const double carbonateSinking = remainingCarbonate > 0.0 ? directCarbon / remainingCarbonate : 0.0;
    if (scx.applySlabCarbon && scx.slabCarbon.carbonateMol) {
        const bool hasLocalSubduction = std::any_of(sc.donorSubductedBasalt.begin(), sc.donorSubductedBasalt.end(),
                                                    [](double w) { return w > 0.0; });
        scx.applySlabCarbon(scx.slabCarbon, {
            .shallowRemovedMol = totals.shallowCarbon,
            .sinkingFraction = carbonateSinking,
            .drainedFraction = drained,
            .arcDissolvedMol = totals.arcDissolvedCarbon,
            .reattachedMol = totals.reattachedCarbon,
            .arrivingMol = totals.arrivingCarbon,
            .detachedMol = totals.detachedCarbon,
            .useFallbackReturn = !ctx.hasCompression,
        }, hasLocalSubduction ? std::span<const double>(sc.donorSubductedBasalt) : std::span<const double>{});
    }
    if (hasLid) scx.lithosphereM = totals.remainingLid / totals.surfaceArea;

    if (edgeSlipAccumM && edgeSlipAccumM->size() == grid.edges.size()) {
        for (const auto& job : sc.allStaged) {
            if (job.depth > 0.0) (*edgeSlipAccumM)[std::size_t(job.edgeIndex)] += job.depth;
        }
    } else if (scx.magmaOceanClosed && !sc.allStaged.empty()) {
        std::vector<double> singleSlip(grid.edges.size(), 0.0);
        for (const auto& job : sc.allStaged) {
            if (job.depth > 0.0) singleSlip[std::size_t(job.edgeIndex)] += job.depth;
        }
        recordStepMegathrustQuake(scx.grid.get(), scx.lid, scx.lithosphereM, scx.ageYears,
                                  scx.magmaOceanClosed, singleSlip, nullptr, outRuptures);
    }
    markSub(prof ? &prof->subFinishUs : nullptr);
}

std::vector<ArcSupply> subductCrust(const SubductionContext& scx, double dtYears, core::Workers* workers,
                                    std::span<const double> compression, std::span<const uint8_t> openedCells,
                                    std::span<double> edgeFlux, std::span<const double> localizedClosing,
                                    std::vector<double>* edgeSlipAccumM,
                                    std::vector<MegathrustRupture>* outRuptures) {
    std::vector<ArcSupply> arcSupply;
    subductCrustInto(scx, dtYears, arcSupply, workers, compression, openedCells, edgeFlux,
                     localizedClosing, edgeSlipAccumM, nullptr, {}, true, {}, true, false, outRuptures);
    return arcSupply;
}

} // namespace derivean::tectonics
