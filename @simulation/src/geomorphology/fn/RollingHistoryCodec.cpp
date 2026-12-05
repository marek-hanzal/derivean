#include "geomorphology/fn/CascadeCache.hpp"

#include "core/fn/ByteCodec.hpp"

#include <bit>
#include <cstdint>

namespace derivean::geomorphology {
namespace {

inline constexpr size_t HistoryHeaderBytes = 24u;
inline constexpr uint32_t MaxHistorySteps = 4096u;
inline constexpr uint32_t MaxHistoryCells = 2000000u;

void putU32(std::vector<uint8_t>& buf, uint32_t v) {
    for (int i = 0; i < 4; ++i) buf.push_back(uint8_t((v >> (8 * i)) & 0xFFu));
}

void putU64(std::vector<uint8_t>& buf, uint64_t v) {
    for (int i = 0; i < 8; ++i) buf.push_back(uint8_t((v >> (8 * i)) & 0xFFu));
}

void putF32(std::vector<uint8_t>& buf, float v) {
    putU32(buf, std::bit_cast<uint32_t>(v));
}

void putF64(std::vector<uint8_t>& buf, double v) {
    putU64(buf, std::bit_cast<uint64_t>(v));
}

bool getU32(std::span<const uint8_t> buf, size_t& off, uint32_t& out) noexcept {
    if (off + 4u > buf.size()) return false;
    uint32_t v = 0u;
    for (int i = 0; i < 4; ++i) v |= uint32_t(buf[off + size_t(i)]) << (8 * i);
    off += 4u;
    out = v;
    return true;
}

bool getU64(std::span<const uint8_t> buf, size_t& off, uint64_t& out) noexcept {
    if (off + 8u > buf.size()) return false;
    uint64_t v = 0u;
    for (int i = 0; i < 8; ++i) v |= uint64_t(buf[off + size_t(i)]) << (8 * i);
    off += 8u;
    out = v;
    return true;
}

bool getF32(std::span<const uint8_t> buf, size_t& off, float& out) noexcept {
    uint32_t bits{};
    if (!getU32(buf, off, bits)) return false;
    out = std::bit_cast<float>(bits);
    return true;
}

bool getF64(std::span<const uint8_t> buf, size_t& off, double& out) noexcept {
    uint64_t bits{};
    if (!getU64(buf, off, bits)) return false;
    out = std::bit_cast<double>(bits);
    return true;
}

void writeFloatVec(std::vector<uint8_t>& buf, const std::vector<float>& vec) {
    putU32(buf, uint32_t(vec.size()));
    for (float v : vec) putF32(buf, v);
}

bool readFloatVec(std::span<const uint8_t> buf, size_t& off, std::vector<float>& out) {
    uint32_t n{};
    if (!getU32(buf, off, n) || n > MaxHistoryCells) return false;
    out.resize(n);
    for (uint32_t i = 0; i < n; ++i) {
        if (!getF32(buf, off, out[i])) return false;
    }
    return true;
}

} // namespace

std::vector<uint8_t> encodeRollingHistory(const RollingHistoryWindow& window) {
    std::vector<uint8_t> raw;
    putU32(raw, window.capacity);
    putU32(raw, window.count);
    // Serialize strictly oldest-to-newest so encoding is canonical and independent of ring wrap offset.
    for (size_t i = 0; i < window.size(); ++i) {
        const RollingHistoryStep* step = rollingHistoryAt(window, i);
        if (!step) break;
        putF64(raw, step->ageYears);
        putF64(raw, step->dtYears);
        putF64(raw, step->seaLevelM);
        putF64(raw, step->tidalRangeM);
        putU64(raw, step->snapshotRevision);
        writeFloatVec(raw, step->upliftM);
        writeFloatVec(raw, step->volcanicFeedM3);
        writeFloatVec(raw, step->divergence);
        writeFloatVec(raw, step->precipMYr);
    }
    const std::vector<uint8_t> comp = core::compressBlock(raw);
    const uint32_t payloadCrc = core::crc32Bytes(raw);
    std::vector<uint8_t> out;
    out.reserve(HistoryHeaderBytes + comp.size());
    putU32(out, CascadeHistoryMagic);
    putU32(out, CascadeCacheSchemaVersion);
    putU32(out, uint32_t(raw.size()));
    putU32(out, uint32_t(comp.size()));
    putU32(out, payloadCrc);
    const uint32_t headerCrc = core::crc32Bytes(std::span<const uint8_t>(out.data(), out.size()));
    putU32(out, headerCrc);
    out.insert(out.end(), comp.begin(), comp.end());
    return out;
}

std::optional<RollingHistoryWindow> decodeRollingHistory(std::span<const uint8_t> bytes) {
    if (bytes.size() < HistoryHeaderBytes) return std::nullopt;
    size_t off = 0u;
    uint32_t magic{}, schema{}, rawSize{}, compSize{}, payloadCrc{}, headerCrc{};
    if (!getU32(bytes, off, magic) || !getU32(bytes, off, schema) || !getU32(bytes, off, rawSize)
        || !getU32(bytes, off, compSize) || !getU32(bytes, off, payloadCrc) || !getU32(bytes, off, headerCrc)) {
        return std::nullopt;
    }
    if (magic != CascadeHistoryMagic || schema != CascadeCacheSchemaVersion) return std::nullopt;
    if (core::crc32Bytes(bytes.subspan(0u, HistoryHeaderBytes - 4u)) != headerCrc) return std::nullopt;
    if (bytes.size() != HistoryHeaderBytes + size_t(compSize) || rawSize == 0u) return std::nullopt;

    const auto rawOpt = core::decompressBlock(bytes.subspan(HistoryHeaderBytes, compSize), size_t(rawSize));
    if (!rawOpt || core::crc32Bytes(*rawOpt) != payloadCrc) return std::nullopt;

    size_t roff = 0u;
    const std::span<const uint8_t> raw(*rawOpt);
    uint32_t cap{}, cnt{};
    if (!getU32(raw, roff, cap) || !getU32(raw, roff, cnt)) return std::nullopt;
    if (cnt > MaxHistorySteps || (cap > 0u && cnt > cap)) return std::nullopt;

    RollingHistoryWindow win{};
    win.capacity = cap;
    for (uint32_t i = 0; i < cnt; ++i) {
        RollingHistoryStep step{};
        if (!getF64(raw, roff, step.ageYears) || !getF64(raw, roff, step.dtYears)
            || !getF64(raw, roff, step.seaLevelM) || !getF64(raw, roff, step.tidalRangeM)
            || !getU64(raw, roff, step.snapshotRevision)
            || !readFloatVec(raw, roff, step.upliftM) || !readFloatVec(raw, roff, step.volcanicFeedM3)
            || !readFloatVec(raw, roff, step.divergence) || !readFloatVec(raw, roff, step.precipMYr)) {
            return std::nullopt;
        }
        pushRollingHistory(win, std::move(step));
    }
    if (roff != raw.size()) return std::nullopt;
    return win;
}

} // namespace derivean::geomorphology
