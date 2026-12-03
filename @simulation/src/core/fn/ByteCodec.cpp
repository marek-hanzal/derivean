// IEEE 802.3 CRC-32 and sliding-window LZ77 block compression (Ziv & Lempel 1977; docs/credits/numerics.md).
#include "core/fn/ByteCodec.hpp"

#include <algorithm>
#include <array>
#include <cstring>

namespace derivean::core {
namespace {

constexpr uint32_t HashBits = 15;
constexpr uint32_t HashSize = 1u << HashBits;
constexpr uint32_t MinMatch = 4;
constexpr uint32_t MaxDistance = 65535;

inline uint32_t readU32(const uint8_t* p) {
    uint32_t v;
    std::memcpy(&v, p, sizeof(v));
    return v;
}

inline uint32_t hash4(uint32_t v) {
    return (v * 2654435761u) >> (32u - HashBits);
}

inline void writeExtraLength(std::vector<uint8_t>& out, size_t extra) {
    while (extra >= 255) {
        out.push_back(255);
        extra -= 255;
    }
    out.push_back(uint8_t(extra));
}

} // namespace

uint32_t crc32Bytes(std::span<const uint8_t> data) {
    static const auto table = [] {
        std::array<uint32_t, 256> t{};
        for (uint32_t i = 0; i < 256; ++i) {
            uint32_t c = i;
            for (int b = 0; b < 8; ++b)
                c = (c & 1u) ? (0xEDB88320u ^ (c >> 1)) : (c >> 1);
            t[i] = c;
        }
        return t;
    }();
    uint32_t crc = 0xFFFFFFFFu;
    for (uint8_t byte : data) crc = table[(crc ^ byte) & 0xFFu] ^ (crc >> 8);
    return crc ^ 0xFFFFFFFFu;
}

std::vector<uint8_t> compressBlock(std::span<const uint8_t> raw) {
    std::vector<uint8_t> out;
    if (raw.empty()) return out;
    out.reserve(raw.size() / 2 + 64);

    std::vector<uint32_t> table(HashSize, 0);
    const uint8_t* src = raw.data();
    const size_t n = raw.size();
    const size_t limit = n > 12 ? n - 12 : 0;

    size_t anchor = 0;
    size_t pos = 0;

    while (pos < limit) {
        const uint32_t h = hash4(readU32(src + pos));
        const size_t ref = table[h];
        table[h] = uint32_t(pos);

        if (ref >= pos || (pos - ref) > MaxDistance || readU32(src + ref) != readU32(src + pos)) {
            ++pos;
            continue;
        }

        size_t matchLen = MinMatch;
        while (pos + matchLen < n && src[ref + matchLen] == src[pos + matchLen]) ++matchLen;

        const size_t litLen = pos - anchor;
        const size_t dist = pos - ref;
        const uint8_t litTok = uint8_t(std::min<size_t>(litLen, 15));
        const uint8_t matTok = uint8_t(std::min<size_t>(matchLen - MinMatch, 15));
        out.push_back(uint8_t((litTok << 4) | matTok));

        if (litLen >= 15) writeExtraLength(out, litLen - 15);
        if (litLen > 0) out.insert(out.end(), src + anchor, src + pos);

        out.push_back(uint8_t(dist & 0xFFu));
        out.push_back(uint8_t((dist >> 8) & 0xFFu));
        if (matchLen - MinMatch >= 15) writeExtraLength(out, matchLen - MinMatch - 15);

        pos += matchLen;
        anchor = pos;
        if (pos >= 2 && pos < limit) table[hash4(readU32(src + pos - 2))] = uint32_t(pos - 2);
    }

    const size_t tailLen = n - anchor;
    const uint8_t litTok = uint8_t(std::min<size_t>(tailLen, 15));
    out.push_back(uint8_t(litTok << 4));
    if (tailLen >= 15) writeExtraLength(out, tailLen - 15);
    if (tailLen > 0) out.insert(out.end(), src + anchor, src + n);
    return out;
}

std::optional<std::vector<uint8_t>> decompressBlock(std::span<const uint8_t> compressed, size_t expectedSize) {
    if (expectedSize == 0) {
        if (!compressed.empty()) return std::nullopt;
        return std::vector<uint8_t>{};
    }
    std::vector<uint8_t> out(expectedSize);
    const uint8_t* src = compressed.data();
    const size_t srcEnd = compressed.size();
    uint8_t* dst = out.data();
    size_t sp = 0;
    size_t dp = 0;

    while (sp < srcEnd) {
        const uint8_t token = src[sp++];
        size_t litLen = token >> 4;
        if (litLen == 15) {
            uint8_t b = 255;
            while (b == 255) {
                if (sp >= srcEnd) return std::nullopt;
                b = src[sp++];
                litLen += b;
            }
        }
        if (litLen > srcEnd - sp || litLen > expectedSize - dp) return std::nullopt;
        if (litLen > 0) {
            std::memcpy(dst + dp, src + sp, litLen);
            sp += litLen;
            dp += litLen;
        }
        if (sp == srcEnd) break;

        if (srcEnd - sp < 2) return std::nullopt;
        const size_t dist = size_t(src[sp]) | (size_t(src[sp + 1]) << 8);
        sp += 2;
        if (dist == 0 || dist > dp) return std::nullopt;

        size_t matchLen = (token & 0x0Fu) + MinMatch;
        if ((token & 0x0Fu) == 15) {
            uint8_t b = 255;
            while (b == 255) {
                if (sp >= srcEnd) return std::nullopt;
                b = src[sp++];
                matchLen += b;
            }
        }
        if (matchLen > expectedSize - dp) return std::nullopt;
        for (size_t k = 0; k < matchLen; ++k) dst[dp + k] = dst[dp - dist + k];
        dp += matchLen;
    }

    if (dp != expectedSize) return std::nullopt;
    return out;
}

} // namespace derivean::core
