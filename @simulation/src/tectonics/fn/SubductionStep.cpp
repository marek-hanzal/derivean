#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/SubductionInternal.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "mantle/fn/Mantle.hpp"
#include "petrology/constant/Crust.hpp"
#include "planet/type/Planet.hpp"
#include "profile/fn/StepProfile.hpp"
#include "carbon/fn/Carbon.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabPath.hpp"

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

void subductCrustInto(planet::Planet& planet, double dtYears, std::vector<ArcSupply>& arcSupply,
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
    const grid::IcoGrid& grid = *planet.grid;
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
    const bool hasLid = !planet.lid.solidLid.empty();
    if (!planet.crust.alteredCrust.empty() && planet.tectonics.slabWater.empty())
        planet.tectonics.slabWater.resize(n);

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
    prepareSubductionColumns(planet, openedCells, cachedColumnLoads, workers, sc, anyDisconnectedCell, maficHost);
    const double drained = -core::exact::expm1(-dtYears / DeepSlabResidenceYears);
    const double carbonatePerMafic = maficHost > 0.0 ? planet.carbon.carbonateMol / maficHost : 0.0;

    SubductionTotals totals{};
    buildTrenchShadowMap(planet, compression, openedCells, anyDisconnectedCell, workers, sc, totals);

    const std::size_t initialPaths = planet.tectonics.underthrust.size();
    const bool hasMantleSamples = planet.mantleCellSamples
        && planet.mantleCellSamples->size() == std::size_t(n)
        && planet.mantle.basis != nullptr;
    const SubductionIntakeContext ctx{
        .dtYears = dtYears,
        .drained = drained,
        .carbonatePerMafic = carbonatePerMafic,
        .hasLid = hasLid,
        .hasSlabPull = !planet.tectonics.slabPullMass.empty(),
        .hasSlabWater = !planet.tectonics.slabWater.empty(),
        .hasAltered = !planet.crust.alteredCrust.empty(),
        .hasCompression = !compression.empty(),
        .hasEdgeFlux = !edgeFlux.empty(),
        .hasEdgeClosing = !precomputedEdgeClosing.empty(),
        .hasFaultSlip = planet.tectonics.faultPlasticSlipM.size() == std::size_t(n),
        .hasVel = planet.lid.velocity.size() == std::size_t(n),
        .hasMantleTemp = planet.mantleTemp.size() == std::size_t(n),
        .hasMantleSamples = hasMantleSamples,
        .mantleCache = hasMantleSamples ? mantle::prepareMantleSampleCache(planet.mantle) : mantle::MantleSampleCache{},
        .compression = compression,
        .openedCells = openedCells,
        .localizedClosing = localizedClosing,
        .precomputedEdgeClosing = precomputedEdgeClosing,
    };
    refreshSlabPathDynamics(planet, ctx, initialPaths, isFirstSubstep, workers, sc);
    markSub(prof ? &prof->subPrepUs : nullptr);

    runSubductionIntakePhase(planet, ctx, workers, sc);
    markSub(prof ? &prof->subPhase1Us : nullptr);

    double initialCarbonate = 0.0;
    const bool anyArcEvents = collectAndBoundStagedJobs(planet, initialPaths, edgeFlux, sc, totals, initialCarbonate);
    runSubductionAdvancePhase(planet, dtYears, workers, sc);
    runSubductionStalledPhase(planet, dtYears, initialPaths, ctx.hasCompression, finalizePaths, compression, workers, sc);
    markSub(prof ? &prof->subPhase2Us : nullptr);

    applyStalledRetractions(planet, initialPaths, hasLid, sc, totals);
    deliverStagedSlabsAndFinalize(planet, dtYears, drained, ctx.hasCompression, ctx.hasSlabWater,
                                  finalizePaths, anyArcEvents, arcSupply, workers, sc, totals);

    planet.ledger.interiorFelsic += totals.sinkingFelsic;
    planet.ledger.interiorBasalt += totals.recycledBasalt;
    releaseSlabWater(planet, totals.remainingWater, totals.returnedWater, totals.retainedWater,
                     totals.reattachedWater, totals.magmaticSedimentWater);
    if (!planet.ocean.marineCellM3.empty() && !sc.touchedArcCells.empty()) {
        for (int32_t cell : sc.touchedArcCells) {
            const double w = sc.stepArcWater[std::size_t(cell)];
            sc.stepArcWater[std::size_t(cell)] = 0.0;
            ocean::placeSurfaceWater(planet.ocean, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterVolume, std::size_t(cell), w);
        }
    }

    planet.carbon.carbonateMol -= totals.shallowCarbon;
    const double directCarbon = maficHost > 0.0 ? std::min(planet.carbon.carbonateMol, initialCarbonate * (totals.sunkMaficHost / maficHost)) : 0.0;
    const double carbonateSinking = planet.carbon.carbonateMol > 0.0 ? directCarbon / planet.carbon.carbonateMol : 0.0;
    carbon::stepSlabCarbon(planet, carbonateSinking, drained, totals.arcDissolvedCarbon, !ctx.hasCompression);
    planet.carbon.carbonateMol += totals.reattachedCarbon;
    planet.carbon.slabMol += totals.arrivingCarbon;
    planet.carbon.mantleMol += totals.detachedCarbon;
    planet.carbon.silicateCalciumMol += totals.detachedCarbon;
    if (hasLid) planet.state.lithosphereM = totals.remainingLid / totals.surfaceArea;

    if (edgeSlipAccumM && edgeSlipAccumM->size() == grid.edges.size()) {
        for (const auto& job : sc.allStaged) {
            if (job.depth > 0.0) (*edgeSlipAccumM)[std::size_t(job.edgeIndex)] += job.depth;
        }
    } else if (planet.state.magmaOceanClosed && !sc.allStaged.empty()) {
        std::vector<double> singleSlip(grid.edges.size(), 0.0);
        for (const auto& job : sc.allStaged) {
            if (job.depth > 0.0) singleSlip[std::size_t(job.edgeIndex)] += job.depth;
        }
        recordStepMegathrustQuake(planet, singleSlip, nullptr, outRuptures);
    }
    markSub(prof ? &prof->subFinishUs : nullptr);
}

std::vector<ArcSupply> subductCrust(planet::Planet& planet, double dtYears, core::Workers* workers,
                                    std::span<const double> compression, std::span<const uint8_t> openedCells,
                                    std::span<double> edgeFlux, std::span<const double> localizedClosing,
                                    std::vector<double>* edgeSlipAccumM,
                                    std::vector<MegathrustRupture>* outRuptures) {
    std::vector<ArcSupply> arcSupply;
    subductCrustInto(planet, dtYears, arcSupply, workers, compression, openedCells, edgeFlux,
                     localizedClosing, edgeSlipAccumM, nullptr, {}, true, {}, true, false, outRuptures);
    return arcSupply;
}

} // namespace derivean::tectonics
