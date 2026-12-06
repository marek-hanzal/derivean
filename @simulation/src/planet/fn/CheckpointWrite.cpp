#include "planet/fn/CheckpointCodec.hpp"
#include "planet/fn/CheckpointEvents.hpp"
#include "planet/fn/CheckpointFabric.hpp"
#include "planet/fn/CheckpointVolcanic.hpp"
#include "planet/fn/WorldSnapshot.hpp"

#include "core/fn/ByteCodec.hpp"
#include "geomorphology/fn/CascadeCache.hpp"
#include "landform/type/Landform.hpp"
#include "channels/type/Channels.hpp"
#include "channels/type/RiverWater.hpp"

#include <algorithm>

namespace derivean::planet {

std::vector<uint8_t> serializePlanet(const Planet& p, uint32_t physicsModelVersion) {
    if (!p.grid) return {};
    BinWriter w;
    w.buf.reserve(std::max<size_t>(4 * 1024 * 1024, size_t(p.grid->cells) * 1200));

    const grid::PlanetaryGridSpec spec = planetGridSpec(p);
    w.pod(p.seed);
    w.pod(int32_t(spec.synopticLevel));
    w.pod(int32_t(spec.tectonicLevel));
    w.pod(int32_t(spec.catchmentLevel));
    w.pod(p.time);
    w.pod(p.pendingYears);
    w.pod(p.nextStepYears);
    w.pod(p.publishedSurfaceAgeYears);
    w.pod(p.ocean.seaLevel);
    w.pod(p.ocean.marineSourceCell);
    w.pod(p.ocean.surfaceWater);
    w.pod(p.climate.weatherDatumM);
    w.pod(p.hydrology.freshwaterVolume);
    w.pod(p.climate.surfaceKelvin);
    w.pod(p.primitiveSilicaMassFraction);
    w.pod(p.ocean.salinity);
    w.pod(p.lid.peakLidSpeedMPerYear);
    w.pod(p.lid.rmsLidSpeedMPerYear);

    w.pod(p.ledger);
    writeCarbon(w, p.carbon);
    writeState(w, p.state);
    w.pod(p.ocean.tideMoments);

    // Mantle dynamic fields (basis is deterministic from seed)
    w.vecPod(p.mantle.temp);
    w.vecPod(p.mantle.velEast);
    w.vecPod(p.mantle.velNorth);
    w.vecPod(p.mantle.divergence);
    w.pod(p.mantle.rmsSpeed);
    w.pod(p.mantle.peakSpeed);
    w.pod(p.mantle.lastStokesScale);
    w.pod(p.mantle.omega);
    w.pod(p.mantle.dayHours);
    w.pod(p.mantle.radiogenicHeat);
    w.vecPod(p.mantle.dynamicTopographyM);
    w.vecPod(p.mantle.plumes);
    w.pod(p.mantle.nextPlumeId);

    // Tectonics
    w.flag(p.tectonics.nucleated);
    w.pod(p.tectonics.lastForceError);
    w.flag(p.tectonics.lastSolveConverged);
    w.vecPod(p.tectonics.damage);
    w.vecPod(p.tectonics.faultPlasticSlipM);
    w.vecPod(p.tectonics.slabBasalt);
    w.vecPod(p.tectonics.slabPullMass);
    w.vecPod(p.tectonics.slabThermalDeficitJ);
    w.vecPod(p.tectonics.slabWater);
    w.vecPod(p.tectonics.arcSupply);
    w.pod(uint64_t(p.tectonics.underthrust.size()));
    for (const auto& c : p.tectonics.underthrust) {
        w.pod(c.donor);
        w.pod(c.edge);
        w.pod(c.path.signedAttachedKg);
        w.pod(c.path.dipRad);
        w.pod(c.path.rollbackPropensity);
        w.pod(c.path.rollbackSpeedMPerYr);
        w.pod(uint64_t(c.path.pending.size()));
        for (const auto& parcel : c.path.pending) w.pod(parcel);
    }

    // Volcanic vents, craters, volcanic feed, event ledger
    w.pod(uint64_t(p.volcanism.vents.size()));
    for (const auto& v : p.volcanism.vents) writeVent(w, v);
    w.pod(uint64_t(p.impacts.craters.size()));
    for (const auto& c : p.impacts.craters) writeCrater(w, c);
    w.vecPod(p.volcanism.feed);
    w.pod(p.events.nextId);
    w.pod(p.events.lastMegathrustAgeYears);
    w.pod(uint64_t(p.events.events.size()));
    for (const auto& e : p.events.events) writeEvent(w, e);

    // Landform (optional fine mesh) and flowing channel water
    w.flag(p.landform != nullptr);
    if (p.landform) {
        w.pod(p.landform->years);
        w.vecPod(p.landform->relief);
        w.vecPod(p.landform->active);
        const bool hasChannels = p.landform->channels && !p.landform->channels->cuts.empty();
        w.flag(hasChannels);
        if (hasChannels) {
            w.pod(uint64_t(p.landform->channels->cuts.size()));
            for (const auto& cut : p.landform->channels->cuts) {
                w.pod(cut.rim);
                w.pod(cut.fraction);
                w.pod(cut.depthM);
            }
        }
    }
    w.vecPod(p.hydrology.landformExchange);
    w.flag(p.riverWater != nullptr);
    if (p.riverWater) {
        w.pod(p.riverWater->volumeM3);
        w.pod(p.riverWater->allocatedM3);
        w.pod(p.riverWater->priorSurfaceWater);
        w.pod(p.riverWater->priorSeaLevel);
        w.pod(p.riverWater->priorFreshwaterVolume);
        w.pod(p.riverWater->priorMarineSourceCell);
        w.pod(uint64_t(p.riverWater->banks.size()));
        for (const auto& bank : p.riverWater->banks) {
            w.pod(bank.face);
            w.pod(bank.bankCorner);
            w.pod(bank.riseM);
            w.pod(bank.depthM);
            w.pod(bank.runM);
            w.pod(bank.flowAxis);
        }
        w.pod(uint64_t(p.riverWater->channels.size()));
        for (const auto& ch : p.riverWater->channels) {
            w.pod(ch.uncutRiseM);
            w.pod(ch.wettedRunM);
            w.pod(ch.depthM);
            w.pod(ch.flowAxis);
        }
        w.pod(uint64_t(p.riverWater->receipts.size()));
        for (const auto& receipt : p.riverWater->receipts) {
            w.pod(receipt.cell);
            w.pod(receipt.priorMarineM3);
        }
        w.pod(uint64_t(p.riverWater->marineRestores.size()));
        for (const auto& restore : p.riverWater->marineRestores) {
            w.pod(restore.cell);
            w.pod(restore.priorPoolLevel);
            w.pod(restore.priorOceanWet);
        }
        w.pod(uint64_t(p.riverWater->freshwaterRestores.size()));
        for (const auto& restore : p.riverWater->freshwaterRestores) {
            w.pod(restore.cell);
            w.pod(restore.priorFreshM3);
            w.pod(restore.priorFreshLevel);
        }
    }

    // Per-cell reservoirs and derived fields
    w.vecPod(p.crust.felsic);
    w.vecPod(p.crust.primordialMafic);
    w.vecPod(p.crust.basalt);
    w.vecPod(p.crust.sediment);
    w.vecPod(p.crust.basaltSediment);
    w.vecPod(p.crust.magmaticCrust);
    w.vecPod(p.crust.alteredCrust);
    w.vecPod(p.lid.solidLid);
    w.vecPod(p.crust.cratonKeel);
    w.vecPod(p.crust.crustAge);
    w.vecPod(p.crust.meltTime);
    w.vecPod(p.crust.underplateAnomalyK);
    w.vecPod(p.crust.magmaShare);
    w.vecPod(p.lid.viscosity);
    w.vecPod(p.lid.velocity);
    w.vecPod(p.lid.divergence);
    w.vecPod(p.lid.shearRate);
    w.vecPod(p.lid.strainRate);
    w.vecPod(p.mantleTemp);
    w.vecPod(p.crust.basement);
    w.vecPod(p.ocean.marineCellM3);
    w.vecPod(p.hydrology.freshwaterCellM3);
    w.vecPod(p.topography.elevation);
    w.vecPod(p.ocean.oceanWet);
    w.vecPod(p.ocean.oceanMask);
    w.vecPod(p.ocean.marinePoolLevel);
    w.vecPod(p.topography.curvature);
    w.vecPod(p.topography.macroGrad);
    w.vecPod(p.crust.crust);
    w.vecPod(p.climate.temperature);
    w.vecPod(p.climate.precipitation);
    w.vecPod(p.crust.geotherm);
    w.vecPod(p.crust.digFloor);
    w.vecPod(p.crust.surfaceGrainShares);
    w.vecPod(p.crust.basaltSurfaceGrainShares);
    w.vecPod(p.hydrology.riverDischarge);
    w.vecPod(p.hydrology.freshwaterLevel);
    w.vecPod(p.hydrology.riverLevel);
    w.pod(p.hydrology.riverWaterBudgetM3);
    w.vecPod(p.hydrology.riverWaterAllowanceM3);
    w.vecPod(p.hydrology.mouthDischargeM3Yr);
    w.vecPod(p.hydrology.sedimentBudgetM3);
    w.vecPod(p.hydrology.downstreamCell);
    w.vecPod(p.hydrology.transportedSedimentM3);
    writeOceanCirculation(w, p.ocean);
    writeIceState(w, p.ice);
    writeStructuralFabric(w, p.tectonics.fabric);
    writeVolcanicDeposits(w, p.volcanicDeposits);
    w.vecPod(geomorphology::encodeRollingHistory(p.rollingHistory));

    const uint32_t crc = core::crc32Bytes(w.buf);
    const std::vector<uint8_t> compressed = core::compressBlock(w.buf);

    BinWriter file;
    file.buf.reserve(kCheckpointHeaderSize + compressed.size());
    file.pod(kCheckpointMagic);
    file.pod(CheckpointSchemaVersion);
    file.pod(physicsModelVersion);
    file.pod(p.seed);
    file.pod(int32_t(spec.synopticLevel));
    file.pod(int32_t(spec.tectonicLevel));
    file.pod(int32_t(spec.catchmentLevel));
    file.pod(p.time);
    file.pod(uint64_t(w.buf.size()));
    file.pod(uint64_t(compressed.size()));
    file.pod(crc);
    file.buf.insert(file.buf.end(), compressed.begin(), compressed.end());
    return file.buf;
}

} // namespace derivean::planet
