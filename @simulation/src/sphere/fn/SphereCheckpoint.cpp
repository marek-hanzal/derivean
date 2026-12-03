// Versioned, CRC32-checked, LZ-compressed binary checkpoint serialization for SpherePlanet (728 lines).
// Persists all authoritative physical fields explicitly field-by-field and reconstructs
// immutable mesh, mantle basis, impactor, and detail-grid caches deterministically on load.
#include "sphere/fn/SphereCheckpoint.hpp"

#include "core/fn/ByteCodec.hpp"
#include "sphere/fn/ChannelProfile.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/Impacts.hpp"
#include "sphere/fn/SphereChannelMesh.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "sphere/type/SphereChannels.hpp"
#include "sphere/type/SphereLandform.hpp"
#include "sphere/type/SphereRiverWater.hpp"

#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>
#include <type_traits>

namespace derivean::sim {
namespace {

constexpr std::array<uint8_t, 4> kMagic{'D', 'R', 'V', 'C'};
constexpr size_t kHeaderSize = 4 + 4 + 4 + 8 + 4 + 8 + 8 + 8 + 4; // 52 bytes
constexpr uint64_t kMaxRawPayloadBytes = 512ULL * 1024ULL * 1024ULL;

struct BinWriter {
    std::vector<uint8_t> buf;

    template<class T>
    void pod(const T& v) {
        static_assert(std::is_trivially_copyable_v<T>);
        const auto* p = reinterpret_cast<const uint8_t*>(&v);
        buf.insert(buf.end(), p, p + sizeof(T));
    }

    void flag(bool b) { pod(uint8_t(b ? 1 : 0)); }

    template<class T>
    void vecPod(const std::vector<T>& v) {
        static_assert(std::is_trivially_copyable_v<T>);
        pod(uint64_t(v.size()));
        if (!v.empty()) {
            const auto* p = reinterpret_cast<const uint8_t*>(v.data());
            buf.insert(buf.end(), p, p + v.size() * sizeof(T));
        }
    }
};

struct BinReader {
    std::span<const uint8_t> data;
    size_t pos{};
    bool ok{true};

    template<class T>
    void pod(T& v) {
        static_assert(std::is_trivially_copyable_v<T>);
        if (!ok || sizeof(T) > data.size() - pos) {
            ok = false;
            return;
        }
        std::memcpy(&v, data.data() + pos, sizeof(T));
        pos += sizeof(T);
    }

    void flag(bool& b) {
        uint8_t u = 0;
        pod(u);
        b = u != 0;
    }

    template<class T>
    void vecPod(std::vector<T>& v, size_t maxCount = 16'000'000) {
        static_assert(std::is_trivially_copyable_v<T>);
        uint64_t count = 0;
        pod(count);
        if (!ok || count > maxCount || count > (data.size() - pos) / sizeof(T)) {
            ok = false;
            return;
        }
        v.resize(size_t(count));
        if (count > 0) {
            std::memcpy(v.data(), data.data() + pos, size_t(count) * sizeof(T));
            pos += size_t(count) * sizeof(T);
        }
    }
};

void writeState(BinWriter& w, const PlanetaryState& s) {
    w.pod(s.co2Bar); w.pod(s.oxygenBar); w.pod(s.mantlePotentialKelvin);
    w.pod(s.coreKelvin); w.pod(s.innerCoreRadiusM); w.pod(s.magneticFieldMicroT);
    w.pod(s.cmbHeatFlux); w.pod(s.equilibratingMeltKgM2);
    w.flag(s.magmaOceanClosed);
    w.pod(s.heatPipeFlux); w.pod(s.magmaExtractionFlux); w.pod(s.volcanicExtrusionKgM2s);
    w.pod(s.ridgeMagmaKm3Yr); w.pod(s.arcMagmaKm3Yr); w.pod(s.plumeMagmaKm3Yr);
    w.pod(s.mantleHeatFlux); w.pod(s.surfaceThermalResponse); w.pod(s.surfacePressurePa);
    w.pod(s.boilingKelvin); w.pod(s.bondAlbedo); w.pod(s.lithosphereM); w.pod(s.felsicMaturity);
    w.pod(s.marineBio); w.pod(s.landFlora); w.pod(s.pelagicChalk);
}

void readState(BinReader& r, PlanetaryState& s) {
    r.pod(s.co2Bar); r.pod(s.oxygenBar); r.pod(s.mantlePotentialKelvin);
    r.pod(s.coreKelvin); r.pod(s.innerCoreRadiusM); r.pod(s.magneticFieldMicroT);
    r.pod(s.cmbHeatFlux); r.pod(s.equilibratingMeltKgM2);
    r.flag(s.magmaOceanClosed);
    r.pod(s.heatPipeFlux); r.pod(s.magmaExtractionFlux); r.pod(s.volcanicExtrusionKgM2s);
    r.pod(s.ridgeMagmaKm3Yr); r.pod(s.arcMagmaKm3Yr); r.pod(s.plumeMagmaKm3Yr);
    r.pod(s.mantleHeatFlux); r.pod(s.surfaceThermalResponse); r.pod(s.surfacePressurePa);
    r.pod(s.boilingKelvin); r.pod(s.bondAlbedo); r.pod(s.lithosphereM); r.pod(s.felsicMaturity);
    r.pod(s.marineBio); r.pod(s.landFlora); r.pod(s.pelagicChalk);
}

void writeCrater(BinWriter& w, const ImpactCrater& c) {
    w.pod(c.id); w.pod(c.unitDir); w.pod(c.impactDirTangent); w.pod(c.kind);
    w.pod(c.formedAtYears); w.pod(c.impactAngleDeg); w.pod(c.ellipticity);
    w.pod(c.radiusM); w.pod(c.depthM); w.pod(c.rimHeightM); w.pod(c.centralPeakM);
    w.pod(c.peakRingM); w.pod(c.ejectaRadiusM); w.pod(c.meltThicknessM);
    w.pod(c.survivingMassKg); w.pod(c.cosReach); w.pod(c.energyJoules); w.pod(c.freshness);
    w.flag(c.excavationAttempted); w.flag(c.excavatedOnGrid);
}

void readCrater(BinReader& r, ImpactCrater& c) {
    r.pod(c.id); r.pod(c.unitDir); r.pod(c.impactDirTangent); r.pod(c.kind);
    r.pod(c.formedAtYears); r.pod(c.impactAngleDeg); r.pod(c.ellipticity);
    r.pod(c.radiusM); r.pod(c.depthM); r.pod(c.rimHeightM); r.pod(c.centralPeakM);
    r.pod(c.peakRingM); r.pod(c.ejectaRadiusM); r.pod(c.meltThicknessM);
    r.pod(c.survivingMassKg); r.pod(c.cosReach); r.pod(c.energyJoules); r.pod(c.freshness);
    r.flag(c.excavationAttempted); r.flag(c.excavatedOnGrid);
}

void writeVent(BinWriter& w, const VolcanicVent& v) {
    const auto& s = v.site;
    w.pod(s.unitDir); w.pod(s.cell); w.pod(s.kind); w.flag(s.submarine);
    w.pod(s.activity); w.flag(s.thrust); w.pod(s.ventElevationM); w.flag(s.silicic);
    w.pod(s.chamberM3); w.pod(s.magmaSupplyM3S); w.pod(s.chamberBirthSeconds); w.pod(s.silicaMassFraction);
}

void readVent(BinReader& r, VolcanicVent& v) {
    auto& s = v.site;
    r.pod(s.unitDir); r.pod(s.cell); r.pod(s.kind); r.flag(s.submarine);
    r.pod(s.activity); r.flag(s.thrust); r.pod(s.ventElevationM); r.flag(s.silicic);
    r.pod(s.chamberM3); r.pod(s.magmaSupplyM3S); r.pod(s.chamberBirthSeconds); r.pod(s.silicaMassFraction);
}

void writeEvent(BinWriter& w, const PlanetaryEvent& e) {
    w.pod(e.id); w.pod(e.kind); w.pod(e.ageYears); w.pod(e.unitDir);
    w.pod(e.energyJoules); w.pod(e.emittedMassKg); w.pod(e.magnitude);
}

void readEvent(BinReader& r, PlanetaryEvent& e) {
    r.pod(e.id); r.pod(e.kind); r.pod(e.ageYears); r.pod(e.unitDir);
    r.pod(e.energyJoules); r.pod(e.emittedMassKg); r.pod(e.magnitude);
}

} // namespace

std::vector<uint8_t> serializeSpherePlanet(const SpherePlanet& p, uint32_t physicsModelVersion) {
    BinWriter w;
    w.buf.reserve(std::max<size_t>(4 * 1024 * 1024, p.grid ? size_t(p.grid->cells) * 1200 : 0));

    const int32_t icoLevel = p.grid ? p.grid->level : 0;
    w.pod(p.seed);
    w.pod(icoLevel);
    w.pod(p.time);
    w.pod(p.pendingYears);
    w.pod(p.nextStepYears);
    w.pod(p.seaLevel);
    w.pod(p.marineSourceCell);
    w.pod(p.surfaceWater);
    w.pod(p.weatherDatumM);
    w.pod(p.freshwaterVolume);
    w.pod(p.surfaceKelvin);
    w.pod(p.primitiveSilicaMassFraction);
    w.pod(p.salinity);
    w.pod(p.peakLidSpeedMPerYear);
    w.pod(p.rmsLidSpeedMPerYear);

    w.pod(p.ledger);
    w.pod(p.carbon);
    writeState(w, p.state);
    w.pod(p.tideMoments);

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
    w.pod(uint64_t(p.volcanicVents.size()));
    for (const auto& v : p.volcanicVents) writeVent(w, v);
    w.pod(uint64_t(p.craters.size()));
    for (const auto& c : p.craters) writeCrater(w, c);
    w.vecPod(p.volcanicFeed);
    w.pod(p.eventLedger.nextId);
    w.pod(uint64_t(p.eventLedger.events.size()));
    for (const auto& e : p.eventLedger.events) writeEvent(w, e);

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
    w.vecPod(p.landformExchange);
    w.flag(p.riverWater != nullptr);
    if (p.riverWater) {
        w.pod(p.riverWater->volumeM3);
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
    w.vecPod(p.felsic);
    w.vecPod(p.primordialMafic);
    w.vecPod(p.basalt);
    w.vecPod(p.sediment);
    w.vecPod(p.basaltSediment);
    w.vecPod(p.magmaticCrust);
    w.vecPod(p.alteredCrust);
    w.vecPod(p.solidLid);
    w.vecPod(p.cratonKeel);
    w.vecPod(p.crustAge);
    w.vecPod(p.meltTime);
    w.vecPod(p.magmaShare);
    w.vecPod(p.viscosity);
    w.vecPod(p.velocity);
    w.vecPod(p.divergence);
    w.vecPod(p.shearRate);
    w.vecPod(p.strainRate);
    w.vecPod(p.mantleTemp);
    w.vecPod(p.basement);
    w.vecPod(p.marineCellM3);
    w.vecPod(p.freshwaterCellM3);
    w.vecPod(p.elevation);
    w.vecPod(p.oceanWet);
    w.vecPod(p.oceanMask);
    w.vecPod(p.marinePoolLevel);
    w.vecPod(p.curvature);
    w.vecPod(p.macroGrad);
    w.vecPod(p.crust);
    w.vecPod(p.temperature);
    w.vecPod(p.precipitation);
    w.vecPod(p.geotherm);
    w.vecPod(p.digFloor);
    w.vecPod(p.riverDischarge);
    w.vecPod(p.freshwaterLevel);
    w.vecPod(p.riverLevel);
    w.vecPod(p.oceanCurrent);
    w.vecPod(p.seaSurfaceTemp);
    w.vecPod(p.oceanSalinity);
    w.vecPod(p.oceanUpwelling);
    w.vecPod(p.seaIce);

    const uint32_t crc = core::crc32Bytes(w.buf);
    const std::vector<uint8_t> compressed = core::compressBlock(w.buf);

    BinWriter file;
    file.buf.reserve(kHeaderSize + compressed.size());
    file.pod(kMagic);
    file.pod(SphereCheckpointSchemaVersion);
    file.pod(physicsModelVersion);
    file.pod(p.seed);
    file.pod(icoLevel);
    file.pod(p.time);
    file.pod(uint64_t(w.buf.size()));
    file.pod(uint64_t(compressed.size()));
    file.pod(crc);
    file.buf.insert(file.buf.end(), compressed.begin(), compressed.end());
    return file.buf;
}

std::optional<SphereCheckpointHeader> peekSphereCheckpoint(std::span<const uint8_t> bytes) {
    if (bytes.size() < kHeaderSize) return std::nullopt;
    BinReader r{bytes};
    std::array<uint8_t, 4> magic{};
    SphereCheckpointHeader h{};
    r.pod(magic);
    r.pod(h.schemaVersion);
    r.pod(h.physicsModelVersion);
    r.pod(h.seed);
    r.pod(h.icoLevel);
    r.pod(h.ageYears);
    r.pod(h.rawPayloadBytes);
    r.pod(h.compressedBytes);
    r.pod(h.payloadCrc32);
    if (!r.ok || magic != kMagic) return std::nullopt;
    if (h.schemaVersion != SphereCheckpointSchemaVersion) return std::nullopt;
    if (h.icoLevel < 0 || h.icoLevel > 8) return std::nullopt;
    if (h.rawPayloadBytes == 0 || h.rawPayloadBytes > kMaxRawPayloadBytes) return std::nullopt;
    if (h.compressedBytes == 0) return std::nullopt;
    return h;
}

SphereCheckpointLoadResult loadSphereCheckpoint(
    std::span<const uint8_t> bytes,
    core::Workers* /*workers*/,
    uint32_t expectedPhysicsModelVersion) {
    SphereCheckpointLoadResult out{};
    if (bytes.size() >= 8) {
        BinReader probe{bytes};
        std::array<uint8_t, 4> magic{};
        uint32_t schemaVersion = 0;
        probe.pod(magic);
        probe.pod(schemaVersion);
        if (probe.ok && magic == kMagic && schemaVersion != SphereCheckpointSchemaVersion) {
            out.status = SphereCheckpointStatus::SchemaVersionMismatch;
            return out;
        }
    }
    const auto header = peekSphereCheckpoint(bytes);
    if (!header) {
        out.status = SphereCheckpointStatus::InvalidHeader;
        return out;
    }
    out.header = header;
    if (header->physicsModelVersion != expectedPhysicsModelVersion) {
        out.status = SphereCheckpointStatus::PhysicsModelMismatch;
        return out;
    }
    if (bytes.size() != kHeaderSize + header->compressedBytes) {
        out.status = SphereCheckpointStatus::TruncatedPayload;
        return out;
    }

    const auto raw = core::decompressBlock(bytes.subspan(kHeaderSize, size_t(header->compressedBytes)),
                                     size_t(header->rawPayloadBytes));
    if (!raw || core::crc32Bytes(*raw) != header->payloadCrc32) {
        out.status = SphereCheckpointStatus::CorruptPayload;
        return out;
    }

    auto decodePayload = [&]() -> std::optional<SpherePlanet> {
    BinReader r{*raw};
    SpherePlanet p;
    int32_t icoLevel = 0;
    r.pod(p.seed);
    r.pod(icoLevel);
    if (!r.ok || p.seed != header->seed || icoLevel != header->icoLevel) return std::nullopt;
    r.pod(p.time);
    r.pod(p.pendingYears);
    r.pod(p.nextStepYears);
    r.pod(p.seaLevel);
    r.pod(p.marineSourceCell);
    r.pod(p.surfaceWater);
    r.pod(p.weatherDatumM);
    r.pod(p.freshwaterVolume);
    r.pod(p.surfaceKelvin);
    r.pod(p.primitiveSilicaMassFraction);
    r.pod(p.salinity);
    r.pod(p.peakLidSpeedMPerYear);
    r.pod(p.rmsLidSpeedMPerYear);

    r.pod(p.ledger);
    r.pod(p.carbon);
    readState(r, p.state);
    r.pod(p.tideMoments);

    // Reconstruct deterministic immutable geometry and mantle basis
    p.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(icoLevel));
    p.impactors = std::make_shared<const std::vector<PrimordialImpactor>>(seedPrimordialImpactors(p.seed));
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
    if (!r.ok || underthrustCount > 2'000'000) return std::nullopt;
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
        if (!r.ok || parcelCount > 4096) return std::nullopt;
        c.path.pending.clear();
        c.path.pending.reserve(size_t(parcelCount));
        for (uint64_t pi = 0; pi < parcelCount; ++pi) {
            SlabPathParcel parcel{};
            r.pod(parcel);
            c.path.pending.push_back(parcel);
        }
    }

    uint64_t ventCount = 0;
    r.pod(ventCount);
    if (!r.ok || ventCount > 65536) return std::nullopt;
    p.volcanicVents.resize(size_t(ventCount));
    for (auto& v : p.volcanicVents) readVent(r, v);

    uint64_t craterCount = 0;
    r.pod(craterCount);
    if (!r.ok || craterCount > 65536) return std::nullopt;
    p.craters.resize(size_t(craterCount));
    for (auto& c : p.craters) readCrater(r, c);

    r.vecPod(p.volcanicFeed);
    r.pod(p.eventLedger.nextId);
    uint64_t eventCount = 0;
    r.pod(eventCount);
    if (!r.ok || eventCount > 65536) return std::nullopt;
    p.eventLedger.events.resize(size_t(eventCount));
    for (auto& e : p.eventLedger.events) readEvent(r, e);

    bool hasLandform = false;
    r.flag(hasLandform);
    if (hasLandform) {
        auto lf = std::make_shared<SphereLandform>();
        lf->grid = grid::makeDetailGrid(p.grid);
        r.pod(lf->years);
        r.vecPod(lf->relief);
        r.vecPod(lf->active);
        bool hasChannels = false;
        r.flag(hasChannels);
        if (hasChannels) {
            uint64_t cutCount = 0;
            r.pod(cutCount);
            if (!r.ok || cutCount == 0 || cutCount > uint64_t(p.grid->triangles.size()) * 16ULL)
                return std::nullopt;
            auto ch = std::make_shared<SphereChannels>();
            ch->cuts.resize(size_t(cutCount));
            for (auto& cut : ch->cuts) {
                r.pod(cut.rim);
                r.pod(cut.fraction);
                r.pod(cut.depthM);
                if (!r.ok) return std::nullopt;
                for (const geometry::Vec3& v : cut.rim) {
                    const double n2 = dot(v, v);
                    if (!std::isfinite(v.x) || !std::isfinite(v.y) || !std::isfinite(v.z) ||
                        !std::isfinite(n2) || std::abs(n2 - 1.0) > 1.0e-4)
                        return std::nullopt;
                }
                for (double f : cut.fraction) {
                    if (!std::isfinite(f) || !(f > 0.0 && f <= ChannelMaxBankShare))
                        return std::nullopt;
                }
                for (double d : cut.depthM) {
                    if (!std::isfinite(d) || d < 0.0) return std::nullopt;
                }
            }
            indexSphereChannels(*p.grid, *ch);
            lf->channels = std::move(ch);
        }
        p.landform = std::move(lf);
    }
    r.vecPod(p.landformExchange);
    bool hasRiverWater = false;
    r.flag(hasRiverWater);
    if (hasRiverWater) {
        auto rw = std::make_shared<SphereRiverWater>();
        r.pod(rw->volumeM3);
        r.pod(rw->priorSurfaceWater);
        r.pod(rw->priorSeaLevel);
        r.pod(rw->priorFreshwaterVolume);
        r.pod(rw->priorMarineSourceCell);
        if (!r.ok || !std::isfinite(rw->volumeM3) || rw->volumeM3 < 0.0
            || !std::isfinite(rw->priorSurfaceWater) || rw->priorSurfaceWater < 0.0
            || !std::isfinite(rw->priorSeaLevel)
            || !std::isfinite(rw->priorFreshwaterVolume) || rw->priorFreshwaterVolume < 0.0
            || rw->priorMarineSourceCell < -1 || rw->priorMarineSourceCell >= p.grid->cells)
            return std::nullopt;
        uint64_t bankCount = 0;
        r.pod(bankCount);
        const size_t coarseTriCount = p.grid->triangles.size();
        const uint64_t maxDetailFaces = uint64_t(coarseTriCount) * 16ULL;
        if (!r.ok || bankCount > maxDetailFaces) return std::nullopt;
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
                return std::nullopt;
            prevFace = bank.face;
            const int32_t coarseFace = bank.face / 16;
            ++rw->coarseFaces[size_t(coarseFace + 1)];
            for (const int32_t corner : p.grid->triangles[size_t(coarseFace)].v)
                rw->supported[size_t(corner)] = 1;
        }
        std::partial_sum(rw->coarseFaces.begin(), rw->coarseFaces.end(), rw->coarseFaces.begin());
        uint64_t channelCount = 0;
        r.pod(channelCount);
        const uint64_t expectedChannels = (p.landform && p.landform->channels) ? uint64_t(p.landform->channels->cuts.size()) : 0ULL;
        if (!r.ok || (channelCount != 0 && channelCount != expectedChannels)) return std::nullopt;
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
                return std::nullopt;
        }
        uint64_t receiptCount = 0;
        r.pod(receiptCount);
        if (!r.ok || receiptCount > uint64_t(p.grid->cells)) return std::nullopt;
        rw->receipts.resize(size_t(receiptCount));
        for (auto& receipt : rw->receipts) {
            r.pod(receipt.cell);
            r.pod(receipt.priorMarineM3);
            if (!r.ok || receipt.cell < 0 || receipt.cell >= p.grid->cells
                || !std::isfinite(receipt.priorMarineM3) || receipt.priorMarineM3 < 0.0)
                return std::nullopt;
        }
        uint64_t restoreCount = 0;
        r.pod(restoreCount);
        if (!r.ok || restoreCount > uint64_t(p.grid->cells)) return std::nullopt;
        rw->marineRestores.resize(size_t(restoreCount));
        for (auto& restore : rw->marineRestores) {
            r.pod(restore.cell);
            r.pod(restore.priorPoolLevel);
            r.pod(restore.priorOceanWet);
            if (!r.ok || restore.cell < 0 || restore.cell >= p.grid->cells
                || !std::isfinite(restore.priorPoolLevel) || restore.priorOceanWet > 1)
                return std::nullopt;
        }
        uint64_t freshRestoreCount = 0;
        r.pod(freshRestoreCount);
        if (!r.ok || freshRestoreCount > uint64_t(p.grid->cells)) return std::nullopt;
        rw->freshwaterRestores.resize(size_t(freshRestoreCount));
        for (auto& restore : rw->freshwaterRestores) {
            r.pod(restore.cell);
            r.pod(restore.priorFreshM3);
            r.pod(restore.priorFreshLevel);
            if (!r.ok || restore.cell < 0 || restore.cell >= p.grid->cells
                || !std::isfinite(restore.priorFreshM3) || restore.priorFreshM3 < 0.0
                || !std::isfinite(restore.priorFreshLevel))
                return std::nullopt;
        }
        p.riverWater = std::move(rw);
    }

    r.vecPod(p.felsic);
    r.vecPod(p.primordialMafic);
    r.vecPod(p.basalt);
    r.vecPod(p.sediment);
    r.vecPod(p.basaltSediment);
    r.vecPod(p.magmaticCrust);
    r.vecPod(p.alteredCrust);
    r.vecPod(p.solidLid);
    r.vecPod(p.cratonKeel);
    r.vecPod(p.crustAge);
    r.vecPod(p.meltTime);
    r.vecPod(p.magmaShare);
    r.vecPod(p.viscosity);
    r.vecPod(p.velocity);
    r.vecPod(p.divergence);
    r.vecPod(p.shearRate);
    r.vecPod(p.strainRate);
    r.vecPod(p.mantleTemp);
    r.vecPod(p.basement);
    r.vecPod(p.marineCellM3);
    r.vecPod(p.freshwaterCellM3);
    r.vecPod(p.elevation);
    r.vecPod(p.oceanWet);
    r.vecPod(p.oceanMask);
    r.vecPod(p.marinePoolLevel);
    r.vecPod(p.curvature);
    r.vecPod(p.macroGrad);
    r.vecPod(p.crust);
    r.vecPod(p.temperature);
    r.vecPod(p.precipitation);
    r.vecPod(p.geotherm);
    r.vecPod(p.digFloor);
    r.vecPod(p.riverDischarge);
    r.vecPod(p.freshwaterLevel);
    r.vecPod(p.riverLevel);
    r.vecPod(p.oceanCurrent);
    r.vecPod(p.seaSurfaceTemp);
    r.vecPod(p.oceanSalinity);
    r.vecPod(p.oceanUpwelling);
    r.vecPod(p.seaIce);

    if (!r.ok || r.pos != raw->size()) return std::nullopt;
    const size_t n = size_t(p.grid->cells);
    if (p.felsic.size() != n || p.basalt.size() != n || p.elevation.size() != n) return std::nullopt;
    if (!p.marineCellM3.empty() && p.marineCellM3.size() != n) return std::nullopt;
    if (!p.tectonics.faultPlasticSlipM.empty() && p.tectonics.faultPlasticSlipM.size() != n) return std::nullopt;
    return p;
    };

    if (auto planet = decodePayload()) {
        out.status = SphereCheckpointStatus::Ok;
        out.planet = std::move(planet);
    } else {
        out.status = SphereCheckpointStatus::CorruptPayload;
    }
    return out;
}

std::optional<SpherePlanet> deserializeSpherePlanet(
    std::span<const uint8_t> bytes,
    core::Workers* workers,
    uint32_t expectedPhysicsModelVersion) {
    return loadSphereCheckpoint(bytes, workers, expectedPhysicsModelVersion).planet;
}

} // namespace derivean::sim
