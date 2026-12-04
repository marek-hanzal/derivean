#include "tectonics/fn/SubductionInternal.hpp"

#include "core/service/Workers.hpp"
#include "ocean/type/OceanState.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/SedimentMelting.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <iterator>
#include <stdexcept>
#include <utility>

namespace derivean::tectonics {

void runSubductionAdvancePhase(const SubductionContext& scx, double dtYears, core::Workers* workers, SubductionScratch& sc) {
    auto& paths = scx.tectonics.underthrust;
    sc.deliveries.assign(sc.allStaged.size(), SlabPathAdvance{});
    const auto phase2Active = [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const auto& job = sc.allStaged[std::size_t(idx)];
            const std::size_t slotIdx = std::size_t(job.slot);
            if (slotIdx < sc.slotDeferredSteps.size() && sc.slotDeferredSteps[slotIdx] > 0) {
                advanceSlabPathStalled(paths[slotIdx].path, dtYears * double(sc.slotDeferredSteps[slotIdx]), job.ambientK);
                sc.slotDeferredSteps[slotIdx] = 0;
                sc.slotCachedWater[slotIdx] = -1.0;
            }
            sc.deliveries[std::size_t(idx)] = advanceSlabPath(paths[slotIdx].path, job.depth, job.intake,
                                                              dtYears, job.ambientK);
        }
    };
    if (workers && sc.allStaged.size() >= 64) workers->parallelFor(int(sc.allStaged.size()), phase2Active, 32);
    else phase2Active(0, int(sc.allStaged.size()));
}

void deliverStagedSlabsAndFinalize(const SubductionContext& scx, double dtYears, double drained,
                                   bool hasCompression, bool hasSlabWater, bool finalizePaths,
                                   bool anyArcEvents, std::vector<ArcSupply>& arcSupply,
                                   core::Workers* workers, SubductionScratch& sc, SubductionTotals& totals) {
    const grid::IcoGrid& grid = *scx.grid;
    const int n = grid.cells;
    auto& paths = scx.tectonics.underthrust;
    auto& slabPullMass = scx.tectonics.slabPullMass;
    auto& slabWater = scx.tectonics.slabWater;
    auto& arcGeometry = scx.tectonics.arcGeometry;

    const bool placeMarineArcWater = !scx.ocean.marineCellM3.empty();
    if (placeMarineArcWater && sc.stepArcWater.size() != std::size_t(n)) sc.stepArcWater.assign(std::size_t(n), 0.0);
    sc.touchedArcCells.clear();
    std::vector<int32_t>* touchedPtr = placeMarineArcWater ? &sc.touchedArcCells : nullptr;
    std::vector<double>* stepWaterPtr = placeMarineArcWater ? &sc.stepArcWater : nullptr;

    const auto arcWedgeFor = [&](int32_t edgeIndex, int side, double dipRad) -> grid::TriangleSample {
        if (dipRad == petrology::SlabDefaultDipRad) {
            if (!arcGeometry || arcGeometry->grid != scx.grid)
                arcGeometry = buildArcGeometry(scx.grid, workers);
            return arcGeometry->wedge[std::size_t(edgeIndex)][side];
        }
        return projectArcWedge(grid, edgeIndex, side, slabArcOffsetM(dipRad));
    };

    for (std::size_t idx = 0; idx < sc.allStaged.size(); ++idx) {
        const auto& job = sc.allStaged[idx];
        const int i = job.cell;
        const uint8_t k = job.side;
        const auto& delivery = sc.deliveries[idx];
        const auto& material = delivery.delivered;
        totals.arrivingCarbon += material.carbonateMol;
        totals.arcDissolvedCarbon += delivery.dissolvedCarbonateMol;
        double& deepBasalt = scx.tectonics.slabBasalt[std::size_t(i)][k];
        deepBasalt += material.basalt + material.basaltSediment + material.residue - job.recycled;
        if (deepBasalt > 0.0 && deepBasalt <= SlabBasaltFlushM3) { totals.recycledBasalt += deepBasalt; deepBasalt = 0.0; }
        if (delivery.deliveredExcessKg != 0.0 && slabPullMass.empty()) slabPullMass.resize(std::size_t(n));
        if (!slabPullMass.empty()) {
            double& mass = slabPullMass[std::size_t(i)][k];
            mass = sc.columns[std::size_t(i)].lidM > 0.0 ? std::max(0.0, mass * (1.0 - drained) + delivery.deliveredExcessKg) : 0.0;
            if (mass < SlabPullFlushKg) mass = 0.0;
        }
        double released = material.shallowFluidWater + material.buriedFluidWater;
        if (hasSlabWater) {
            auto& water = slabWater[std::size_t(i)][k];
            const double bShallow = water.shallow * drained;
            const double bBuried = water.buried * drained;
            water.shallow += material.shallowWater - bShallow;
            water.buried += material.buriedWater - bBuried;
            if (water.shallow + water.buried <= SlabWaterFlushM3) {
                totals.retainedWater += water.shallow + water.buried;
                water = {};
            } else {
                totals.remainingWater += water.shallow + water.buried;
            }
            const double legacyReturned = hasCompression
                ? 0.0 : (bShallow * ShallowSlabWaterReturn + bBuried * BuriedSlabWaterReturn);
            released += legacyReturned;
            totals.retainedWater += (bShallow + bBuried) - legacyReturned;
        } else if (material.shallowWater > 0.0 || material.buriedWater > 0.0) {
            totals.retainedWater += material.shallowWater + material.buriedWater;
        }

        double meltedSediment = 0.0, relaminatedSediment = 0.0;
        const double activeDipRad = paths[std::size_t(job.slot)].path.dipRad;
        if (material.felsicSediment > 0.0 && released > 0.0 && delivery.arcTopPressurePa >= 2.5e9) {
            const double meltPa = std::min(delivery.arcTopPressurePa, petrology::WetPeliteMaximumPressurePa);
            const petrology::SedimentMelt sm = petrology::sedimentMelt(meltPa, delivery.arcTopKelvin,
                                                                       material.felsicSediment, released);
            if (sm.volumeM3 > 0.0) {
                meltedSediment = sm.volumeM3;
                released -= sm.waterM3;
                totals.magmaticSedimentWater += sm.waterM3;
                if (scx.crust.magmaticCrust.empty()) scx.crust.magmaticCrust.resize(std::size_t(n));
                const int side = grid.edges[std::size_t(job.edgeIndex)].left == i ? 0 : 1;
                const grid::TriangleSample wedge = arcWedgeFor(job.edgeIndex, side, activeDipRad);
                const double meltEnthalpy = sm.volumeM3 * petrology::FelsicDensity
                    * (petrology::SilicateFusionJkg + petrology::SilicateHeatCapacity * std::max(0.0, sm.kelvin - scx.surfaceKelvin));
                supplySedimentMelt(scx.crust.magmaticCrust, wedge, {sm.volumeM3, meltEnthalpy, sm.waterM3});
                const double meltFrac = meltedSediment / material.felsicSediment;
                const double residualSed = std::max(0.0, material.felsicSediment - meltedSediment);
                constexpr double RelaminationMeltThreshold = 0.25;
                constexpr double MaxDiapirDetachmentShare = 0.80;
                const double relamShare = MaxDiapirDetachmentShare
                    * std::clamp(meltFrac / RelaminationMeltThreshold, 0.0, 1.0);
                if (relamShare > 0.0 && residualSed > 0.0) {
                    if (scx.crust.felsic.empty()) scx.crust.felsic.resize(std::size_t(n), 0.0);
                    relaminatedSediment = residualSed * relamShare;
                    relaminateFelsic(scx.crust.felsic, wedge, relaminatedSediment);
                }
            }
        }
        totals.sinkingFelsic += material.felsicSediment - meltedSediment - relaminatedSediment;
        totals.returnedWater += released;

        const auto& edge = grid.edges[std::size_t(job.edgeIndex)];
        const int other = edge.left == i ? edge.right : edge.left;
        const auto& pathPending = paths[std::size_t(job.slot)].path.pending;
        const double arcPathM = slabArcPathM(activeDipRad);
        const bool reachesArc = (material != SlabPathMaterial{})
            || (!pathPending.empty() && pathPending.front().farM >= arcPathM - 1.0);
        const bool drivesWedge = job.depth > 0.0 && dtYears > 0.0 && reachesArc && sc.columns[std::size_t(other)].lidM > 0.0;
        if (job.recycled > SlabBasaltFlushM3 || released > 0.0 || drivesWedge) {
            anyArcEvents = true;
            const int side = edge.left == i ? 0 : 1;
            const grid::TriangleSample wedge = arcWedgeFor(job.edgeIndex, side, activeDipRad);
            supplyWedge(arcSupply, wedge,
                        {job.recycled, released,
                         drivesWedge ? job.depth * edge.length : 0.0,
                         drivesWedge ? dtYears * edge.length : 0.0,
                         drivesWedge ? activeDipRad * dtYears * edge.length : 0.0},
                        touchedPtr, stepWaterPtr);
        }
    }

    if (anyArcEvents) {
        for (const auto& out : sc.blockOuts) {
            for (const auto& ev : out.arcEvents) {
                const grid::TriangleSample wedge = arcWedgeFor(ev.edge, ev.side, ev.dipRad);
                supplyWedge(arcSupply, wedge, {ev.recycled, ev.released}, touchedPtr, stepWaterPtr);
            }
        }
    }

    if (finalizePaths) {
        const auto pathOrder = [](const SlabPathContact& a, const SlabPathContact& b) {
            return a.donor < b.donor || (a.donor == b.donor && a.edge < b.edge);
        };
        std::size_t write = 0;
        for (std::size_t read = 0; read < paths.size(); ++read) {
            if (!paths[read].path.pending.empty()) {
                if (write != read) paths[write] = std::move(paths[read]);
                ++write;
            }
        }
        paths.resize(write);
        const auto splitIt = std::is_sorted_until(paths.begin(), paths.end(), pathOrder);
        if (splitIt != paths.end()) {
            std::sort(splitIt, paths.end(), pathOrder);
            if (splitIt != paths.begin()) {
                sc.mergeBuf.clear();
                sc.mergeBuf.reserve(paths.size());
                std::merge(std::make_move_iterator(paths.begin()), std::make_move_iterator(splitIt),
                           std::make_move_iterator(splitIt), std::make_move_iterator(paths.end()),
                           std::back_inserter(sc.mergeBuf), pathOrder);
                paths.swap(sc.mergeBuf);
            }
        }
    }
}

} // namespace derivean::tectonics
