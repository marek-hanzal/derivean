#include "planet/fn/CheckpointCodec.hpp"
#include "planet/fn/CheckpointEvents.hpp"

#include "core/fn/ByteCodec.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "impacts/fn/Impacts.hpp"
#include "mantle/fn/Mantle.hpp"

#include <array>
#include <utility>

namespace derivean::planet {
namespace {

bool isValidGridSpec(grid::PlanetaryGridSpec spec) noexcept {
    return spec.synopticLevel >= 0 && spec.tectonicLevel >= spec.synopticLevel
        && spec.tectonicLevel <= 7 && spec.catchmentLevel >= spec.tectonicLevel
        && spec.catchmentLevel <= 8;
}

bool readPlanetCore(BinReader& r, const CheckpointHeader& header, Planet& p) {
    grid::PlanetaryGridSpec spec{};
    r.pod(p.seed);
    r.pod(spec.synopticLevel);
    r.pod(spec.tectonicLevel);
    r.pod(spec.catchmentLevel);
    if (!r.ok || p.seed != header.seed || spec != header.gridSpec) return false;
    r.pod(p.time);
    r.pod(p.pendingYears);
    r.pod(p.nextStepYears);
    r.pod(p.publishedSurfaceAgeYears);
    r.pod(p.ocean.seaLevel);
    r.pod(p.ocean.marineSourceCell);
    r.pod(p.ocean.surfaceWater);
    r.pod(p.climate.weatherDatumM);
    r.pod(p.hydrology.freshwaterVolume);
    r.pod(p.climate.surfaceKelvin);
    r.pod(p.primitiveSilicaMassFraction);
    r.pod(p.ocean.salinity);
    r.pod(p.lid.peakLidSpeedMPerYear);
    r.pod(p.lid.rmsLidSpeedMPerYear);

    r.pod(p.ledger);
    readCarbon(r, p.carbon);
    readState(r, p.state);
    r.pod(p.ocean.tideMoments);

    // Reconstruct deterministic immutable semantic grid hierarchy and mantle basis
    p.grids = grid::makePlanetaryGrids(header.gridSpec);
    p.grid = p.grids.tectonic;
    p.impacts.impactors = std::make_shared<const std::vector<impacts::PrimordialImpactor>>(impacts::seedPrimordialImpactors(p.seed));
    p.mantle = mantle::makeMantle(p.seed);
    {
        const grid::IcoGrid& grid = *p.grid;
        const spectral::SpectralBasis& mb = p.mantle.spectralBasis();
        auto samples = std::make_shared<std::vector<mantle::MantleInterpolation>>();
        samples->reserve(size_t(grid.cells));
        for (geometry::Vec3 centre : grid.centre) samples->push_back(mantle::mantleInterpolation(mb, centre));
        p.mantleCellSamples = std::move(samples);

        auto surfSamples = std::make_shared<std::vector<grid::TriangleSample>>();
        surfSamples->reserve(size_t(mb.nLat) * size_t(mb.nLon));
        int32_t hint = -1;
        for (int j = 0; j < mb.nLat; ++j) {
            const double cosLat = mb.cosLat[size_t(j)];
            for (int i = 0; i < mb.nLon; ++i) {
                const geometry::Vec3 u{cosLat * mb.cosLon[size_t(i)], cosLat * mb.sinLon[size_t(i)], mb.mu[size_t(j)]};
                const grid::TriangleSample sample = grid::locateTriangle(grid, u, hint);
                surfSamples->push_back(sample);
                hint = sample.v[0];
            }
        }
        p.mantleSurfaceSamples = std::move(surfSamples);
    }

    r.vecPod(p.mantle.temp);
    r.vecPod(p.mantle.velEast);
    r.vecPod(p.mantle.velNorth);
    r.vecPod(p.mantle.divergence);
    r.pod(p.mantle.rmsSpeed);
    r.pod(p.mantle.peakSpeed);
    r.pod(p.mantle.lastStokesScale);
    r.pod(p.mantle.omega);
    r.pod(p.mantle.dayHours);
    r.pod(p.mantle.radiogenicHeat);
    r.vecPod(p.mantle.dynamicTopographyM);
    r.vecPod(p.mantle.plumes);
    r.pod(p.mantle.nextPlumeId);

    r.flag(p.tectonics.nucleated);
    r.pod(p.tectonics.lastForceError);
    r.flag(p.tectonics.lastSolveConverged);
    r.vecPod(p.tectonics.damage);
    r.vecPod(p.tectonics.faultPlasticSlipM);
    r.vecPod(p.tectonics.slabBasalt);
    r.vecPod(p.tectonics.slabPullMass);
    r.vecPod(p.tectonics.slabThermalDeficitJ);
    r.vecPod(p.tectonics.slabWater);
    r.vecPod(p.tectonics.arcSupply);
    uint64_t underthrustCount = 0;
    r.pod(underthrustCount);
    if (!r.ok || underthrustCount > 2'000'000) return false;
    p.tectonics.underthrust.resize(size_t(underthrustCount));
    for (auto& c : p.tectonics.underthrust) {
        r.pod(c.donor);
        r.pod(c.edge);
        r.pod(c.path.signedAttachedKg);
        r.pod(c.path.dipRad);
        r.pod(c.path.rollbackPropensity);
        r.pod(c.path.rollbackSpeedMPerYr);
        uint64_t parcelCount = 0;
        r.pod(parcelCount);
        if (!r.ok || parcelCount > 4096) return false;
        c.path.pending.clear();
        c.path.pending.reserve(size_t(parcelCount));
        for (uint64_t pi = 0; pi < parcelCount; ++pi) {
            tectonics::SlabPathParcel parcel{};
            r.pod(parcel);
            c.path.pending.push_back(parcel);
        }
    }

    uint64_t ventCount = 0;
    r.pod(ventCount);
    if (!r.ok || ventCount > 65536) return false;
    p.volcanism.vents.resize(size_t(ventCount));
    for (auto& v : p.volcanism.vents) readVent(r, v);

    uint64_t craterCount = 0;
    r.pod(craterCount);
    if (!r.ok || craterCount > 65536) return false;
    p.impacts.craters.resize(size_t(craterCount));
    for (auto& c : p.impacts.craters) readCrater(r, c);

    r.vecPod(p.volcanism.feed);
    r.pod(p.events.nextId);
    r.pod(p.events.lastMegathrustAgeYears);
    uint64_t eventCount = 0;
    r.pod(eventCount);
    if (!r.ok || eventCount > 65536) return false;
    p.events.events.resize(size_t(eventCount));
    for (auto& e : p.events.events) readEvent(r, e);
    p.events.maintainOrderAndCap();
    return r.ok;
}

} // namespace

std::optional<CheckpointHeader> peekCheckpoint(std::span<const uint8_t> bytes) {
    if (bytes.size() < kCheckpointHeaderSize) return std::nullopt;
    BinReader r{bytes};
    std::array<uint8_t, 4> magic{};
    CheckpointHeader h{};
    r.pod(magic);
    r.pod(h.schemaVersion);
    r.pod(h.physicsModelVersion);
    r.pod(h.seed);
    r.pod(h.gridSpec.synopticLevel);
    r.pod(h.gridSpec.tectonicLevel);
    r.pod(h.gridSpec.catchmentLevel);
    r.pod(h.ageYears);
    r.pod(h.rawPayloadBytes);
    r.pod(h.compressedBytes);
    r.pod(h.payloadCrc32);
    if (!r.ok || magic != kCheckpointMagic) return std::nullopt;
    if (h.schemaVersion != CheckpointSchemaVersion) return std::nullopt;
    if (!isValidGridSpec(h.gridSpec)) return std::nullopt;
    if (h.rawPayloadBytes == 0 || h.rawPayloadBytes > kMaxCheckpointRawPayloadBytes) return std::nullopt;
    if (h.compressedBytes == 0) return std::nullopt;
    return h;
}

CheckpointLoadResult loadCheckpoint(
    std::span<const uint8_t> bytes,
    core::Workers* /*workers*/,
    uint32_t expectedPhysicsModelVersion,
    std::optional<grid::PlanetaryGridSpec> expectedGridSpec) {
    CheckpointLoadResult out{};
    if (bytes.size() >= 8) {
        BinReader probe{bytes};
        std::array<uint8_t, 4> magic{};
        uint32_t schemaVersion = 0;
        probe.pod(magic);
        probe.pod(schemaVersion);
        if (probe.ok && magic == kCheckpointMagic && schemaVersion != CheckpointSchemaVersion) {
            out.status = CheckpointStatus::SchemaVersionMismatch;
            return out;
        }
    }
    const auto header = peekCheckpoint(bytes);
    if (!header) {
        out.status = CheckpointStatus::InvalidHeader;
        return out;
    }
    out.header = header;
    if (header->physicsModelVersion != expectedPhysicsModelVersion) {
        out.status = CheckpointStatus::PhysicsModelMismatch;
        return out;
    }
    if (expectedGridSpec && header->gridSpec != *expectedGridSpec) {
        out.status = CheckpointStatus::GridSpecMismatch;
        return out;
    }
    if (bytes.size() < kCheckpointHeaderSize
        || (bytes.size() - kCheckpointHeaderSize) != header->compressedBytes) {
        out.status = CheckpointStatus::TruncatedPayload;
        return out;
    }

    const auto raw = core::decompressBlock(bytes.subspan(kCheckpointHeaderSize, size_t(header->compressedBytes)),
                                     size_t(header->rawPayloadBytes));
    if (!raw || core::crc32Bytes(*raw) != header->payloadCrc32) {
        out.status = CheckpointStatus::CorruptPayload;
        return out;
    }

    BinReader r{*raw};
    Planet p;
    if (readPlanetCore(r, *header, p) && readPlanetSurface(r, p) && r.ok && r.pos == raw->size()) {
        out.status = CheckpointStatus::Ok;
        out.planet = std::move(p);
    } else {
        out.status = CheckpointStatus::CorruptPayload;
    }
    return out;
}

std::optional<Planet> deserializePlanet(
    std::span<const uint8_t> bytes,
    core::Workers* workers,
    uint32_t expectedPhysicsModelVersion,
    std::optional<grid::PlanetaryGridSpec> expectedGridSpec) {
    return loadCheckpoint(bytes, workers, expectedPhysicsModelVersion, expectedGridSpec).planet;
}

} // namespace derivean::planet
