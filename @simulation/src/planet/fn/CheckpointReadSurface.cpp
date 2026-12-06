#include "planet/fn/CheckpointCodec.hpp"
#include "planet/fn/CheckpointFabric.hpp"
#include "planet/fn/CheckpointVolcanic.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"

#include "landform/type/Landform.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "channels/fn/ChannelMesh.hpp"
#include "hydrology/fn/ChannelProfile.hpp"
#include "channels/type/Channels.hpp"
#include "channels/type/RiverWater.hpp"
#include "geomorphology/fn/CascadeCache.hpp"

#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::planet {

bool readPlanetSurface(BinReader& r, Planet& p) {
    bool hasLandform = false;
    r.flag(hasLandform);
    if (hasLandform) {
        auto lf = std::make_shared<landform::Landform>();
        lf->grid = p.grids.catchmentDetail ? p.grids.catchmentDetail : grid::makeDetailGrid(p.grid);
        r.pod(lf->years);
        r.vecPod(lf->relief);
        r.vecPod(lf->active);
        bool hasChannels = false;
        r.flag(hasChannels);
        if (hasChannels) {
            uint64_t cutCount = 0;
            r.pod(cutCount);
            const uint64_t maxCuts = uint64_t(p.grid->triangles.size()) * uint64_t(lf->grid->descendantsPerCoarseFace());
            if (!r.ok || cutCount == 0 || cutCount > maxCuts)
                return false;
            auto ch = std::make_shared<channels::Channels>();
            ch->cuts.resize(size_t(cutCount));
            for (auto& cut : ch->cuts) {
                r.pod(cut.rim);
                r.pod(cut.fraction);
                r.pod(cut.depthM);
                if (!r.ok) return false;
                for (const geometry::Vec3& v : cut.rim) {
                    const double n2 = dot(v, v);
                    if (!std::isfinite(v.x) || !std::isfinite(v.y) || !std::isfinite(v.z) ||
                        !std::isfinite(n2) || std::abs(n2 - 1.0) > 1.0e-4)
                        return false;
                }
                for (double f : cut.fraction) {
                    if (!std::isfinite(f) || !(f > 0.0 && f <= hydrology::ChannelMaxBankShare))
                        return false;
                }
                for (double d : cut.depthM) {
                    if (!std::isfinite(d) || d < 0.0) return false;
                }
            }
            channels::indexChannels(*p.grid, *ch);
            lf->channels = std::move(ch);
        }
        p.landform = std::move(lf);
    }
    r.vecPod(p.hydrology.landformExchange);
    bool hasRiverWater = false;
    r.flag(hasRiverWater);
    if (hasRiverWater) {
        auto rw = std::make_shared<channels::RiverWater>();
        r.pod(rw->volumeM3);
        r.pod(rw->allocatedM3);
        r.pod(rw->priorSurfaceWater);
        r.pod(rw->priorSeaLevel);
        r.pod(rw->priorFreshwaterVolume);
        r.pod(rw->priorMarineSourceCell);
        if (!r.ok || !std::isfinite(rw->volumeM3) || rw->volumeM3 < 0.0
            || !std::isfinite(rw->allocatedM3) || rw->allocatedM3 < 0.0 || rw->allocatedM3 > rw->volumeM3 * (1.0 + 1e-12)
            || !std::isfinite(rw->priorSurfaceWater) || rw->priorSurfaceWater < 0.0
            || !std::isfinite(rw->priorSeaLevel)
            || !std::isfinite(rw->priorFreshwaterVolume) || rw->priorFreshwaterVolume < 0.0
            || rw->priorMarineSourceCell < -1 || rw->priorMarineSourceCell >= p.grid->cells)
            return false;
        uint64_t bankCount = 0;
        r.pod(bankCount);
        const size_t coarseTriCount = p.grid->triangles.size();
        const int32_t desc = (p.landform && p.landform->grid)
            ? p.landform->grid->descendantsPerCoarseFace()
            : (p.grids.catchmentDetail ? p.grids.catchmentDetail->descendantsPerCoarseFace() : 16);
        const uint64_t maxDetailFaces = uint64_t(coarseTriCount) * uint64_t(desc);
        if (!r.ok || bankCount > maxDetailFaces) return false;
        rw->banks.resize(size_t(bankCount));
        rw->coarseFaces.resize(coarseTriCount + 1);
        rw->supported.resize(size_t(p.grid->cells));
        int32_t prevFace = -1;
        for (auto& bank : rw->banks) {
            r.pod(bank.face);
            r.pod(bank.bankCorner);
            r.pod(bank.riseM);
            r.pod(bank.depthM);
            r.pod(bank.runM);
            r.pod(bank.flowAxis);
            if (!r.ok || bank.face <= prevFace || uint64_t(bank.face) >= maxDetailFaces || bank.bankCorner >= 3
                || !std::isfinite(bank.riseM) || !(bank.riseM > 0.0)
                || !std::isfinite(bank.depthM) || bank.depthM < 0.0 || bank.depthM > bank.riseM
                || !std::isfinite(bank.runM) || bank.runM < 0.0
                || !std::isfinite(bank.flowAxis.x) || !std::isfinite(bank.flowAxis.y) || !std::isfinite(bank.flowAxis.z))
                return false;
            prevFace = bank.face;
            const int32_t coarseFace = bank.face / desc;
            ++rw->coarseFaces[size_t(coarseFace + 1)];
            for (const int32_t corner : p.grid->triangles[size_t(coarseFace)].v)
                rw->supported[size_t(corner)] = 1;
        }
        std::partial_sum(rw->coarseFaces.begin(), rw->coarseFaces.end(), rw->coarseFaces.begin());
        uint64_t channelCount = 0;
        r.pod(channelCount);
        const uint64_t expectedChannels = (p.landform && p.landform->channels) ? uint64_t(p.landform->channels->cuts.size()) : 0ULL;
        if (!r.ok || (channelCount != 0 && channelCount != expectedChannels)) return false;
        rw->channels.resize(size_t(channelCount));
        for (auto& ch : rw->channels) {
            r.pod(ch.uncutRiseM);
            r.pod(ch.wettedRunM);
            r.pod(ch.depthM);
            r.pod(ch.flowAxis);
            if (!r.ok || !std::isfinite(ch.uncutRiseM[0]) || !std::isfinite(ch.uncutRiseM[1])
                || !std::isfinite(ch.wettedRunM[0]) || ch.wettedRunM[0] < 0.0
                || !std::isfinite(ch.wettedRunM[1]) || ch.wettedRunM[1] < 0.0
                || !std::isfinite(ch.depthM) || ch.depthM < 0.0
                || !std::isfinite(ch.flowAxis.x) || !std::isfinite(ch.flowAxis.y) || !std::isfinite(ch.flowAxis.z))
                return false;
        }
        uint64_t receiptCount = 0;
        r.pod(receiptCount);
        if (!r.ok || receiptCount > uint64_t(p.grid->cells)) return false;
        rw->receipts.resize(size_t(receiptCount));
        for (auto& receipt : rw->receipts) {
            r.pod(receipt.cell);
            r.pod(receipt.priorMarineM3);
            if (!r.ok || receipt.cell < 0 || receipt.cell >= p.grid->cells
                || !std::isfinite(receipt.priorMarineM3) || receipt.priorMarineM3 < 0.0)
                return false;
        }
        uint64_t restoreCount = 0;
        r.pod(restoreCount);
        if (!r.ok || restoreCount > uint64_t(p.grid->cells)) return false;
        rw->marineRestores.resize(size_t(restoreCount));
        for (auto& restore : rw->marineRestores) {
            r.pod(restore.cell);
            r.pod(restore.priorPoolLevel);
            r.pod(restore.priorOceanWet);
            if (!r.ok || restore.cell < 0 || restore.cell >= p.grid->cells
                || !std::isfinite(restore.priorPoolLevel) || restore.priorOceanWet > 1)
                return false;
        }
        uint64_t freshRestoreCount = 0;
        r.pod(freshRestoreCount);
        if (!r.ok || freshRestoreCount > uint64_t(p.grid->cells)) return false;
        rw->freshwaterRestores.resize(size_t(freshRestoreCount));
        for (auto& restore : rw->freshwaterRestores) {
            r.pod(restore.cell);
            r.pod(restore.priorFreshM3);
            r.pod(restore.priorFreshLevel);
            if (!r.ok || restore.cell < 0 || restore.cell >= p.grid->cells
                || !std::isfinite(restore.priorFreshM3) || restore.priorFreshM3 < 0.0
                || !std::isfinite(restore.priorFreshLevel))
                return false;
        }
        rw->reachesFilled = !rw->banks.empty() || !rw->channels.empty() || rw->allocatedM3 > 0.0;
        p.riverWater = std::move(rw);
    }

    r.vecPod(p.crust.felsic);
    r.vecPod(p.crust.primordialMafic);
    r.vecPod(p.crust.basalt);
    r.vecPod(p.crust.sediment);
    r.vecPod(p.crust.basaltSediment);
    r.vecPod(p.crust.magmaticCrust);
    r.vecPod(p.crust.alteredCrust);
    r.vecPod(p.lid.solidLid);
    r.vecPod(p.crust.cratonKeel);
    r.vecPod(p.crust.crustAge);
    r.vecPod(p.crust.meltTime);
    r.vecPod(p.crust.underplateAnomalyK);
    r.vecPod(p.crust.magmaShare);
    r.vecPod(p.lid.viscosity);
    r.vecPod(p.lid.velocity);
    r.vecPod(p.lid.divergence);
    r.vecPod(p.lid.shearRate);
    r.vecPod(p.lid.strainRate);
    r.vecPod(p.mantleTemp);
    r.vecPod(p.crust.basement);
    r.vecPod(p.ocean.marineCellM3);
    r.vecPod(p.hydrology.freshwaterCellM3);
    r.vecPod(p.topography.elevation);
    r.vecPod(p.ocean.oceanWet);
    r.vecPod(p.ocean.oceanMask);
    r.vecPod(p.ocean.marinePoolLevel);
    r.vecPod(p.topography.curvature);
    r.vecPod(p.topography.macroGrad);
    r.vecPod(p.crust.crust);
    r.vecPod(p.climate.temperature);
    r.vecPod(p.climate.precipitation);
    r.vecPod(p.crust.geotherm);
    r.vecPod(p.crust.digFloor);
    r.vecPod(p.crust.surfaceGrainShares);
    r.vecPod(p.crust.basaltSurfaceGrainShares);
    r.vecPod(p.hydrology.riverDischarge);
    r.vecPod(p.hydrology.freshwaterLevel);
    r.vecPod(p.hydrology.riverLevel);
    r.pod(p.hydrology.riverWaterBudgetM3);
    r.vecPod(p.hydrology.riverWaterAllowanceM3);
    r.vecPod(p.hydrology.mouthDischargeM3Yr);
    r.vecPod(p.hydrology.sedimentBudgetM3);
    r.vecPod(p.hydrology.downstreamCell);
    r.vecPod(p.hydrology.transportedSedimentM3);

    if (!r.ok) return false;
    const size_t n = size_t(p.grid->cells);
    if (!readOceanCirculation(r, p.ocean, n)) return false;
    if (!readIceState(r, p.ice, n)) return false;
    if (!readStructuralFabric(r, p.tectonics.fabric, n, p.grid->edges.size())) return false;
    if (!readVolcanicDeposits(r, p.volcanicDeposits)) return false;
    std::vector<uint8_t> rollingBytes;
    r.vecPod(rollingBytes);
    if (!r.ok) return false;
    if (rollingBytes.empty()) geomorphology::clearRollingHistory(p.rollingHistory);
    else if (auto hist = geomorphology::decodeRollingHistory(rollingBytes)) p.rollingHistory = std::move(*hist);
    else return false;
    tectonics::rebuildFaultIndex(*p.grid, p.tectonics.fabric);
    if (p.crust.felsic.size() != n || p.crust.basalt.size() != n || p.topography.elevation.size() != n) return false;
    if (!p.crust.surfaceGrainShares.empty() && p.crust.surfaceGrainShares.size() != n) return false;
    if (!p.crust.basaltSurfaceGrainShares.empty() && p.crust.basaltSurfaceGrainShares.size() != n) return false;
    if (!p.crust.underplateAnomalyK.empty() && p.crust.underplateAnomalyK.size() != n) return false;
    for (float k : p.crust.underplateAnomalyK)
        if (!std::isfinite(k) || k < 0.0f) return false;
    if (!p.ocean.marineCellM3.empty() && p.ocean.marineCellM3.size() != n) return false;
    if (!std::isfinite(p.hydrology.riverWaterBudgetM3) || p.hydrology.riverWaterBudgetM3 < 0.0) return false;
    if (!p.hydrology.riverWaterAllowanceM3.empty() && p.hydrology.riverWaterAllowanceM3.size() != n) return false;
    if (!p.hydrology.mouthDischargeM3Yr.empty() && p.hydrology.mouthDischargeM3Yr.size() != n) return false;
    if (!p.hydrology.sedimentBudgetM3.empty() && p.hydrology.sedimentBudgetM3.size() != n) return false;
    if (!p.hydrology.downstreamCell.empty() && p.hydrology.downstreamCell.size() != n) return false;
    for (int32_t d : p.hydrology.downstreamCell)
        if (d < -1 || d >= p.grid->cells) return false;
    if (!p.hydrology.transportedSedimentM3.empty() && p.hydrology.transportedSedimentM3.size() != n) return false;
    if (!p.tectonics.faultPlasticSlipM.empty() && p.tectonics.faultPlasticSlipM.size() != n) return false;
    return true;
}

} // namespace derivean::planet
