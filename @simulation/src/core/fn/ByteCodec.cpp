// IEEE 802.3 CRC-32 (slicing-by-8) and sliding-window LZ77 block compression (Ziv & Lempel 1977; docs/credits/numerics.md).
#include "core/fn/ByteCodec.hpp"

#include <algorithm>
#include <array>
#include <bit>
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

inline uint64_t readU64(const uint8_t* p) {
    uint64_t v;
    std::memcpy(&v, p, sizeof(v));
    return v;
}

inline uint32_t hash4(uint32_t v) {
    return (v * 2654435761u) >> (32u - HashBits);
}

inline uint8_t* writeExtraLength(uint8_t* op, size_t extra) {
    while (extra >= 255) {
        *op++ = 255;
        extra -= 255;
    }
    *op++ = uint8_t(extra);
    return op;
}

inline size_t extendMatch(const uint8_t* ref, const uint8_t* cur, size_t maxLen) {
    size_t len = MinMatch;
    if constexpr (std::endian::native == std::endian::little) {
        while (len + 8 <= maxLen) {
            const uint64_t diff = readU64(ref + len) ^ readU64(cur + len);
            if (diff != 0) return len + size_t(std::countr_zero(diff) >> 3);
            len += 8;
        }
    }
    while (len < maxLen && ref[len] == cur[len]) ++len;
    return len;
}

} // namespace

uint32_t crc32Bytes(std::span<const uint8_t> data) {
    static const auto table = [] {
        std::array<std::array<uint32_t, 256>, 8> t{};
        for (uint32_t i = 0; i < 256; ++i) {
            uint32_t c = i;
            for (int b = 0; b < 8; ++b)
                c = (c & 1u) ? (0xEDB88320u ^ (c >> 1)) : (c >> 1);
            t[0][i] = c;
        }
        for (size_t k = 1; k < 8; ++k) {
            for (uint32_t i = 0; i < 256; ++i) {
                const uint32_t prev = t[k - 1][i];
                t[k][i] = (prev >> 8) ^ t[0][prev & 0xFFu];
            }
        }
        return t;
    }();
    uint32_t crc = 0xFFFFFFFFu;
    const uint8_t* p = data.data();
    const size_t n = data.size();
    size_t i = 0;
    if constexpr (std::endian::native == std::endian::little) {
        while (i + 8 <= n) {
            const uint32_t lo = crc ^ readU32(p + i);
            const uint32_t hi = readU32(p + i + 4);
            crc = table[7][lo & 0xFFu]
                ^ table[6][(lo >> 8) & 0xFFu]
                ^ table[5][(lo >> 16) & 0xFFu]
                ^ table[4][(lo >> 24) & 0xFFu]
                ^ table[3][hi & 0xFFu]
                ^ table[2][(hi >> 8) & 0xFFu]
                ^ table[1][(hi >> 16) & 0xFFu]
                ^ table[0][(hi >> 24) & 0xFFu];
            i += 8;
        }
    }
    for (; i < n; ++i) crc = table[0][(crc ^ p[i]) & 0xFFu] ^ (crc >> 8);
    return crc ^ 0xFFFFFFFFu;
}

std::vector<uint8_t> compressBlock(std::span<const uint8_t> raw) {
    std::vector<uint8_t> out;
    if (raw.empty()) return out;
    const size_t n = raw.size();
    // Exact worst-case bound for this token format (matches consume >=4B for <=3B overhead; only extra-length runs expand).
    out.resize(n + n / 255 + 64);
    uint8_t* const outBase = out.data();
    uint8_t* op = outBase;

    std::vector<uint32_t> table(HashSize, 0);
    const uint8_t* const src = raw.data();
    const size_t limit = n > 12 ? n - 12 : 0;

    size_t anchor = 0;
    size_t pos = 0;

    while (pos < limit) {
        const uint32_t cur = readU32(src + pos);
        const uint32_t h = hash4(cur);
        const size_t ref = table[h];
        table[h] = uint32_t(pos);

        if (ref >= pos || (pos - ref) > MaxDistance || readU32(src + ref) != cur) {
            ++pos;
            continue;
        }

        const size_t matchLen = extendMatch(src + ref, src + pos, n - pos);

        const size_t litLen = pos - anchor;
        const size_t dist = pos - ref;
        const uint8_t litTok = uint8_t(std::min<size_t>(litLen, 15));
        const uint8_t matTok = uint8_t(std::min<size_t>(matchLen - MinMatch, 15));
        *op++ = uint8_t((litTok << 4) | matTok);

        if (litLen >= 15) op = writeExtraLength(op, litLen - 15);
        if (litLen > 0) {
            std::memcpy(op, src + anchor, litLen);
            op += litLen;
        }

        *op++ = uint8_t(dist & 0xFFu);
        *op++ = uint8_t((dist >> 8) & 0xFFu);
        if (matchLen - MinMatch >= 15) op = writeExtraLength(op, matchLen - MinMatch - 15);

        pos += matchLen;
        anchor = pos;
        if (pos >= 2 && pos < limit) table[hash4(readU32(src + pos - 2))] = uint32_t(pos - 2);
    }

    const size_t tailLen = n - anchor;
    const uint8_t litTok = uint8_t(std::min<size_t>(tailLen, 15));
    *op++ = uint8_t(litTok << 4);
    if (tailLen >= 15) op = writeExtraLength(op, tailLen - 15);
    if (tailLen > 0) {
        std::memcpy(op, src + anchor, tailLen);
        op += tailLen;
    }
    out.resize(size_t(op - outBase));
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
        if (dist >= matchLen) {
            std::memcpy(dst + dp, dst + dp - dist, matchLen);
        } else if (dist >= 8) {
            size_t k = 0;
            while (k + 8 <= matchLen) {
                std::memcpy(dst + dp + k, dst + dp - dist + k, 8);
                k += 8;
            }
            for (; k < matchLen; ++k) dst[dp + k] = dst[dp - dist + k];
        } else {
            for (size_t k = 0; k < matchLen; ++k) dst[dp + k] = dst[dp - dist + k];
        }
        dp += matchLen;
    }

    if (dp != expectedSize) return std::nullopt;
    return out;
}

} // namespace derivean::core
