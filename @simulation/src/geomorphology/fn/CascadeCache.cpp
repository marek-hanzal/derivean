#include "geomorphology/fn/CascadeCache.hpp"

#include "core/fn/ByteCodec.hpp"
#include "core/fn/Hash.hpp"

#include <bit>
#include <cstdint>

namespace derivean::geomorphology {
namespace {

inline constexpr size_t TileHeaderBytes = 56u;
inline constexpr uint32_t MaxTileNodes = 262144u;
inline constexpr uint32_t MaxTileCrossings = 65536u;

void putU32(std::vector<uint8_t>& buf, uint32_t v) {
    for (int i = 0; i < 4; ++i) buf.push_back(uint8_t((v >> (8 * i)) & 0xFFu));
}
void putU64(std::vector<uint8_t>& buf, uint64_t v) {
    for (int i = 0; i < 8; ++i) buf.push_back(uint8_t((v >> (8 * i)) & 0xFFu));
}
void putF64(std::vector<uint8_t>& buf, double v) { putU64(buf, std::bit_cast<uint64_t>(v)); }

bool getU32(std::span<const uint8_t> buf, size_t& off, uint32_t& out) noexcept {
    if (off + 4u > buf.size()) return false;
    uint32_t v = 0u;
    for (int i = 0; i < 4; ++i) v |= uint32_t(buf[off + size_t(i)]) << (8 * i);
    off += 4u; out = v; return true;
}
bool getU64(std::span<const uint8_t> buf, size_t& off, uint64_t& out) noexcept {
    if (off + 8u > buf.size()) return false;
    uint64_t v = 0u;
    for (int i = 0; i < 8; ++i) v |= uint64_t(buf[off + size_t(i)]) << (8 * i);
    off += 8u; out = v; return true;
}
bool getF64(std::span<const uint8_t> buf, size_t& off, double& out) noexcept {
    uint64_t bits{};
    if (!getU64(buf, off, bits)) return false;
    out = std::bit_cast<double>(bits); return true;
}

void writeDoubleVec(std::vector<uint8_t>& buf, const std::vector<double>& vec) {
    for (double v : vec) putF64(buf, v);
}
bool readDoubleVec(std::span<const uint8_t> buf, size_t& off, size_t count, std::vector<double>& out) {
    out.resize(count);
    for (size_t i = 0; i < count; ++i) if (!getF64(buf, off, out[i])) return false;
    return true;
}

} // namespace

std::vector<uint8_t> encodeCascadeTile(const CascadeTile& tile) {
    if (!tile.valid()) return {};
    std::vector<uint8_t> raw;
    const size_t n = tile.nodeCount();
    raw.reserve(192u + n * 18u * sizeof(double) + tile.riverCrossings.size() * 96u);

    putU32(raw, tile.intervals);
    putU32(raw, tile.apron);
    putU32(raw, uint32_t(tile.tier));
    putU32(raw, uint32_t(tile.riverCrossings.size()));
    const uint32_t tileFlags = (tile.hasWaterIdentity ? 1u : 0u)
                             | (tile.hasStratigraphy ? 2u : 0u)
                             | (tile.hasStructuralForcing ? 4u : 0u);
    putU32(raw, tileFlags);
    putU32(raw, tile.historyStepCount);
    putF64(raw, tile.seaLevelM);
    putF64(raw, tile.planetRadiusM);
    putF64(raw, tile.ageYears);
    putF64(raw, tile.bedrockToSedimentIntegral);
    putF64(raw, tile.historySeaLevelDeltaM);

    const auto& pb = tile.parentBudget;
    putF64(raw, pb.areaSum); putF64(raw, pb.elevationIntegral);
    putF64(raw, pb.bedrockIntegral); putF64(raw, pb.sedimentIntegral);
    putF64(raw, pb.waterIntegral); putF64(raw, pb.iceIntegral);
    putF64(raw, pb.dischargeIntegral);
    for (double v : pb.lithologyIntegral) putF64(raw, v);

    for (const auto& rc : tile.riverCrossings) {
        putU64(raw, rc.reachId); putU64(raw, rc.revision);
        putF64(raw, rc.crossingDir.x); putF64(raw, rc.crossingDir.y); putF64(raw, rc.crossingDir.z);
        putF64(raw, rc.downstreamDir.x); putF64(raw, rc.downstreamDir.y); putF64(raw, rc.downstreamDir.z);
        putF64(raw, rc.waterSurfaceElevationM); putF64(raw, rc.bedElevationM); putF64(raw, rc.dischargeM3Yr);
        putU32(raw, (rc.isMarineOutlet ? 1u : 0u) | (rc.impounded ? 2u : 0u) | (rc.isBoundaryInflow ? 4u : 0u));
    }

    writeDoubleVec(raw, tile.elevationM);
    writeDoubleVec(raw, tile.bedrockM);
    writeDoubleVec(raw, tile.sedimentM);
    writeDoubleVec(raw, tile.waterDepthM);
    writeDoubleVec(raw, tile.iceThicknessM);
    writeDoubleVec(raw, tile.riverDischargeM3Yr);
    writeDoubleVec(raw, tile.slope);
    writeDoubleVec(raw, tile.nodeWeight);
    for (const auto& l : tile.lithology) for (double sh : l.shares) putF64(raw, sh);
    if (tile.hasWaterIdentity) {
        writeDoubleVec(raw, tile.marineHeadM);
        writeDoubleVec(raw, tile.freshwaterDepthM);
        writeDoubleVec(raw, tile.riverDepthM);
        raw.insert(raw.end(), tile.isMarineConnected.begin(), tile.isMarineConnected.end());
    }
    if (tile.hasStratigraphy) {
        writeDoubleVec(raw, tile.topLayerCompetence);
        writeDoubleVec(raw, tile.subLayerCompetence);
        writeDoubleVec(raw, tile.contactDepthM);
    }
    if (tile.hasStructuralForcing) {
        for (const auto& sf : tile.structural) {
            putF64(raw, sf.strikeAxis.x); putF64(raw, sf.strikeAxis.y); putF64(raw, sf.strikeAxis.z);
            putF64(raw, sf.orogenIntensity); putF64(raw, sf.faultThrowM); putF64(raw, sf.faultSignedDistM);
            putF64(raw, sf.convergenceRate); putF64(raw, sf.crustThicknessM); putF64(raw, sf.exhumationM);
            putF64(raw, sf.volcanicEdificeM); putF64(raw, sf.groundTempK); putF64(raw, sf.precipMYr);
            raw.push_back(uint8_t(sf.regime));
            raw.push_back(sf.valid ? 1u : 0u);
        }
    }

    const std::vector<uint8_t> comp = core::compressBlock(raw);
    const uint32_t payloadCrc = core::crc32Bytes(raw);
    std::vector<uint8_t> out;
    out.reserve(TileHeaderBytes + comp.size());
    putU32(out, CascadeTileMagic); putU32(out, CascadeCacheSchemaVersion);
    putU32(out, tile.physicsModelVersion); putU32(out, geometry::GeometryVersion);
    putU64(out, geometry::packTileKey(tile.key)); putU64(out, tile.seed); putU64(out, tile.snapshotRevision);
    putU32(out, uint32_t(raw.size())); putU32(out, uint32_t(comp.size())); putU32(out, payloadCrc);
    putU32(out, core::crc32Bytes(std::span<const uint8_t>(out.data(), out.size())));
    out.insert(out.end(), comp.begin(), comp.end());
    return out;
}

std::optional<CascadeTile> decodeCascadeTile(std::span<const uint8_t> bytes, uint32_t expectedPhysicsVersion) {
    if (bytes.size() < TileHeaderBytes) return std::nullopt;
    size_t off = 0u;
    uint32_t magic{}, schema{}, physVer{}, geomVer{}, rawSize{}, compSize{}, payloadCrc{}, headerCrc{};
    uint64_t packedKey{}, seed{}, revision{};
    if (!getU32(bytes, off, magic) || !getU32(bytes, off, schema) || !getU32(bytes, off, physVer)
        || !getU32(bytes, off, geomVer) || !getU64(bytes, off, packedKey) || !getU64(bytes, off, seed)
        || !getU64(bytes, off, revision) || !getU32(bytes, off, rawSize) || !getU32(bytes, off, compSize)
        || !getU32(bytes, off, payloadCrc) || !getU32(bytes, off, headerCrc)) return std::nullopt;
    if (magic != CascadeTileMagic || schema != CascadeCacheSchemaVersion || geomVer != geometry::GeometryVersion) return std::nullopt;
    if (expectedPhysicsVersion != 0u && physVer != expectedPhysicsVersion) return std::nullopt;
    if (core::crc32Bytes(bytes.subspan(0u, TileHeaderBytes - 4u)) != headerCrc) return std::nullopt;
    if (bytes.size() != TileHeaderBytes + size_t(compSize) || rawSize == 0u) return std::nullopt;

    const geometry::TileKey key = geometry::unpackTileKey(packedKey);
    if (!geometry::isValidTileKey(key)) return std::nullopt;
    const auto rawOpt = core::decompressBlock(bytes.subspan(TileHeaderBytes, compSize), size_t(rawSize));
    if (!rawOpt || core::crc32Bytes(*rawOpt) != payloadCrc) return std::nullopt;

    CascadeTile tile{};
    tile.key = key; tile.seed = seed; tile.snapshotRevision = revision; tile.physicsModelVersion = physVer;
    size_t roff = 0u;
    const std::span<const uint8_t> raw(*rawOpt);
    uint32_t tierRaw{}, crossingCount{}, tileFlags{};
    if (!getU32(raw, roff, tile.intervals) || !getU32(raw, roff, tile.apron)
        || !getU32(raw, roff, tierRaw) || !getU32(raw, roff, crossingCount)
        || !getU32(raw, roff, tileFlags) || !getU32(raw, roff, tile.historyStepCount)
        || !getF64(raw, roff, tile.seaLevelM) || !getF64(raw, roff, tile.planetRadiusM)
        || !getF64(raw, roff, tile.ageYears) || !getF64(raw, roff, tile.bedrockToSedimentIntegral)
        || !getF64(raw, roff, tile.historySeaLevelDeltaM)) return std::nullopt;
    if (tierRaw > 2u || tile.intervals == 0u || tile.nodeCount() > MaxTileNodes || crossingCount > MaxTileCrossings) return std::nullopt;
    tile.tier = static_cast<CascadeTier>(tierRaw);
    tile.hasWaterIdentity = (tileFlags & 1u) != 0u;
    tile.hasStratigraphy = (tileFlags & 2u) != 0u;
    tile.hasStructuralForcing = (tileFlags & 4u) != 0u;

    auto& pb = tile.parentBudget;
    if (!getF64(raw, roff, pb.areaSum) || !getF64(raw, roff, pb.elevationIntegral)
        || !getF64(raw, roff, pb.bedrockIntegral) || !getF64(raw, roff, pb.sedimentIntegral)
        || !getF64(raw, roff, pb.waterIntegral) || !getF64(raw, roff, pb.iceIntegral)
        || !getF64(raw, roff, pb.dischargeIntegral)) return std::nullopt;
    for (double& v : pb.lithologyIntegral) if (!getF64(raw, roff, v)) return std::nullopt;

    tile.riverCrossings.resize(crossingCount);
    for (uint32_t i = 0; i < crossingCount; ++i) {
        auto& rc = tile.riverCrossings[i];
        uint32_t flags{};
        if (!getU64(raw, roff, rc.reachId) || !getU64(raw, roff, rc.revision)
            || !getF64(raw, roff, rc.crossingDir.x) || !getF64(raw, roff, rc.crossingDir.y) || !getF64(raw, roff, rc.crossingDir.z)
            || !getF64(raw, roff, rc.downstreamDir.x) || !getF64(raw, roff, rc.downstreamDir.y) || !getF64(raw, roff, rc.downstreamDir.z)
            || !getF64(raw, roff, rc.waterSurfaceElevationM) || !getF64(raw, roff, rc.bedElevationM)
            || !getF64(raw, roff, rc.dischargeM3Yr) || !getU32(raw, roff, flags)) return std::nullopt;
        rc.isMarineOutlet = (flags & 1u) != 0u;
        rc.impounded = (flags & 2u) != 0u;
        rc.isBoundaryInflow = (flags & 4u) != 0u;
    }

    const size_t n = tile.nodeCount();
    if (!readDoubleVec(raw, roff, n, tile.elevationM) || !readDoubleVec(raw, roff, n, tile.bedrockM)
        || !readDoubleVec(raw, roff, n, tile.sedimentM) || !readDoubleVec(raw, roff, n, tile.waterDepthM)
        || !readDoubleVec(raw, roff, n, tile.iceThicknessM) || !readDoubleVec(raw, roff, n, tile.riverDischargeM3Yr)
        || !readDoubleVec(raw, roff, n, tile.slope) || !readDoubleVec(raw, roff, n, tile.nodeWeight)) return std::nullopt;
    tile.lithology.resize(n);
    for (size_t i = 0; i < n; ++i)
        for (double& sh : tile.lithology[i].shares) if (!getF64(raw, roff, sh)) return std::nullopt;

    tile.marineHeadM.assign(n, CascadeDryHeadM);
    tile.freshwaterDepthM.assign(n, 0.0);
    tile.riverDepthM.assign(n, 0.0);
    tile.isMarineConnected.assign(n, 0u);
    if (tile.hasWaterIdentity) {
        if (!readDoubleVec(raw, roff, n, tile.marineHeadM) || !readDoubleVec(raw, roff, n, tile.freshwaterDepthM)
            || !readDoubleVec(raw, roff, n, tile.riverDepthM) || roff + n > raw.size()) return std::nullopt;
        tile.isMarineConnected.assign(raw.begin() + std::ptrdiff_t(roff), raw.begin() + std::ptrdiff_t(roff + n));
        roff += n;
    }
    tile.topLayerCompetence.assign(n, 0.5);
    tile.subLayerCompetence.assign(n, 0.5);
    tile.contactDepthM.assign(n, 0.0);
    if (tile.hasStratigraphy) {
        if (!readDoubleVec(raw, roff, n, tile.topLayerCompetence) || !readDoubleVec(raw, roff, n, tile.subLayerCompetence)
            || !readDoubleVec(raw, roff, n, tile.contactDepthM)) return std::nullopt;
    }
    tile.structural.assign(n, CascadeStructuralForcing{});
    if (tile.hasStructuralForcing) {
        for (size_t i = 0; i < n; ++i) {
            auto& sf = tile.structural[i];
            if (!getF64(raw, roff, sf.strikeAxis.x) || !getF64(raw, roff, sf.strikeAxis.y) || !getF64(raw, roff, sf.strikeAxis.z)
                || !getF64(raw, roff, sf.orogenIntensity) || !getF64(raw, roff, sf.faultThrowM) || !getF64(raw, roff, sf.faultSignedDistM)
                || !getF64(raw, roff, sf.convergenceRate) || !getF64(raw, roff, sf.crustThicknessM) || !getF64(raw, roff, sf.exhumationM)
                || !getF64(raw, roff, sf.volcanicEdificeM) || !getF64(raw, roff, sf.groundTempK) || !getF64(raw, roff, sf.precipMYr)
                || roff + 2u > raw.size()) return std::nullopt;
            sf.regime = static_cast<CascadeTectonicRegime>(raw[roff++]);
            sf.valid = (raw[roff++] != 0u);
        }
    }
    if (roff != raw.size() || !tile.valid()) return std::nullopt;
    return tile;
}

uint64_t hashCascadeTile(const CascadeTile& tile) {
    const std::vector<uint8_t> bytes = encodeCascadeTile(tile);
    uint64_t h = 0xcbf29ce484222325ULL;
    for (uint8_t b : bytes) { h ^= uint64_t(b); h *= 0x100000001b3ULL; }
    return core::scramble(h ^ uint64_t(bytes.size()));
}

} // namespace derivean::geomorphology
