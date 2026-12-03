#include "ocean/fn/WaterBasinsInternal.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <type_traits>
#include <utility>

namespace derivean::ocean {
namespace {

inline uint32_t floatToOrderKey(float v) {
    uint32_t u = std::bit_cast<uint32_t>(v);
    if (u == 0x80000000u) u = 0; // canonicalize -0.0f == +0.0f
    return (u & 0x80000000u) ? ~u : (u | 0x80000000u);
}

inline uint64_t doubleToOrderKey(double v) {
    uint64_t u = std::bit_cast<uint64_t>(v);
    if (u == 0x8000000000000000ULL) u = 0; // canonicalize -0.0 == +0.0
    return (u & 0x8000000000000000ULL) ? ~u : (u | 0x8000000000000000ULL);
}

template <class ValT>
std::span<const ValT> radixSort32(uint32_t* srcK, uint32_t* dstK, ValT* srcV, ValT* dstV, size_t count,
                                  uint32_t c0[2048], uint32_t c1[2048], uint32_t c2[1024]) {
    const uint32_t firstK = srcK[0];
    auto runPass = [&](uint32_t* counts, int buckets, int shift, uint32_t mask) {
        if (counts[(firstK >> shift) & mask] == uint32_t(count)) return;
        uint32_t off = 0;
        for (int b = 0; b < buckets; ++b) {
            const uint32_t c = counts[b];
            counts[b] = off;
            off += c;
        }
        for (size_t i = 0; i < count; ++i) {
            const uint32_t k = srcK[i];
            const uint32_t pos = counts[(k >> shift) & mask]++;
            dstK[pos] = k;
            dstV[pos] = srcV[i];
        }
        std::swap(srcK, dstK);
        std::swap(srcV, dstV);
    };
    runPass(c0, 2048, 0, 0x7FFu);
    runPass(c1, 2048, 11, 0x7FFu);
    runPass(c2, 1024, 22, 0x3FFu);
    return {srcV, count};
}

template <class ValT>
std::span<const ValT> radixSort64(uint64_t* srcK, uint64_t* dstK, ValT* srcV, ValT* dstV, size_t count,
                                  uint32_t counts[8][256]) {
    const uint64_t firstK = srcK[0];
    for (int byte = 0; byte < 8; ++byte) {
        const int shift = byte * 8;
        if (counts[byte][(firstK >> shift) & 0xFFu] == uint32_t(count)) continue;
        uint32_t offset = 0;
        for (int b = 0; b < 256; ++b) {
            const uint32_t c = counts[byte][b];
            counts[byte][b] = offset;
            offset += c;
        }
        for (size_t i = 0; i < count; ++i) {
            const uint64_t k = srcK[i];
            const uint32_t pos = counts[byte][(k >> shift) & 0xFFu]++;
            dstK[pos] = k;
            dstV[pos] = srcV[i];
        }
        std::swap(srcK, dstK);
        std::swap(srcV, dstV);
    }
    return {srcV, count};
}

template <class FloorT>
std::span<const int32_t> sortCellsByFloorImpl(std::span<const FloorT> floor, BasinWorkspace& ws, bool& isAllFloat) {
    const size_t cells = floor.size();
    ws.idxA.resize(cells);
    ws.idxB.resize(cells);
    isAllFloat = true;
    if (cells == 0) return {ws.idxA.data(), 0};

    ws.fKeysA.resize(cells);
    uint32_t c0[2048]{}, c1[2048]{}, c2[1024]{};
    if constexpr (std::is_same_v<FloorT, float>) {
        for (size_t i = 0; i < cells; ++i) {
            const uint32_t k = floatToOrderKey(floor[i]);
            ws.fKeysA[i] = k;
            ws.idxA[i] = int32_t(i);
            ++c0[k & 0x7FFu];
            ++c1[(k >> 11) & 0x7FFu];
            ++c2[(k >> 22) & 0x3FFu];
        }
    } else {
        constexpr double MaxFloat = double(std::numeric_limits<float>::max());
        for (size_t i = 0; i < cells; ++i) {
            const double v = floor[i];
            if (!(v >= -MaxFloat && v <= MaxFloat)) {
                isAllFloat = false;
                break;
            }
            const float f = float(v);
            if (double(f) != v) {
                isAllFloat = false;
                break;
            }
            const uint32_t k = floatToOrderKey(f);
            ws.fKeysA[i] = k;
            ws.idxA[i] = int32_t(i);
            ++c0[k & 0x7FFu];
            ++c1[(k >> 11) & 0x7FFu];
            ++c2[(k >> 22) & 0x3FFu];
        }
    }
    if (isAllFloat) {
        ws.fKeysB.resize(cells);
        return radixSort32(ws.fKeysA.data(), ws.fKeysB.data(), ws.idxA.data(), ws.idxB.data(), cells, c0, c1, c2);
    }

    ws.keysA.resize(cells);
    ws.keysB.resize(cells);
    uint32_t counts[8][256]{};
    for (size_t i = 0; i < cells; ++i) {
        const uint64_t k = doubleToOrderKey(double(floor[i]));
        ws.keysA[i] = k;
        ws.idxA[i] = int32_t(i);
        ++counts[0][k & 0xFFu];
        ++counts[1][(k >> 8) & 0xFFu];
        ++counts[2][(k >> 16) & 0xFFu];
        ++counts[3][(k >> 24) & 0xFFu];
        ++counts[4][(k >> 32) & 0xFFu];
        ++counts[5][(k >> 40) & 0xFFu];
        ++counts[6][(k >> 48) & 0xFFu];
        ++counts[7][(k >> 56) & 0xFFu];
    }
    return radixSort64(ws.keysA.data(), ws.keysB.data(), ws.idxA.data(), ws.idxB.data(), cells, counts);
}

} // namespace

BasinWorkspace& basinWorkspace() {
    static thread_local BasinWorkspace ws;
    return ws;
}

std::span<const int32_t> sortCellsByFloor(std::span<const float> floor, BasinWorkspace& ws, bool& isAllFloat) {
    return sortCellsByFloorImpl(floor, ws, isAllFloat);
}

std::span<const int32_t> sortCellsByFloor(std::span<const double> floor, BasinWorkspace& ws, bool& isAllFloat) {
    return sortCellsByFloorImpl(floor, ws, isAllFloat);
}

// Stable LSD radix sort of cross-catchment edges by height; input order is strictly
// ascending grid edge index so ties break deterministically by lowest edge index.
std::span<const CrossEdge> sortCrossEdges(BasinWorkspace& ws, size_t count, bool isAllFloat) {
    if (count <= 1) return {ws.crossA.data(), count};
    ws.crossB.resize(count);
    if (isAllFloat) {
        ws.edgeFKeysA.resize(count);
        ws.edgeFKeysB.resize(count);
        uint32_t c0[2048]{}, c1[2048]{}, c2[1024]{};
        for (size_t i = 0; i < count; ++i) {
            const uint32_t k = floatToOrderKey(float(ws.crossA[i].height));
            ws.edgeFKeysA[i] = k;
            ++c0[k & 0x7FFu];
            ++c1[(k >> 11) & 0x7FFu];
            ++c2[(k >> 22) & 0x3FFu];
        }
        return radixSort32(ws.edgeFKeysA.data(), ws.edgeFKeysB.data(), ws.crossA.data(), ws.crossB.data(), count, c0, c1, c2);
    }

    ws.edgeDKeysA.resize(count);
    ws.edgeDKeysB.resize(count);
    uint32_t counts[8][256]{};
    for (size_t i = 0; i < count; ++i) {
        const uint64_t k = doubleToOrderKey(ws.crossA[i].height);
        ws.edgeDKeysA[i] = k;
        ++counts[0][k & 0xFFu];
        ++counts[1][(k >> 8) & 0xFFu];
        ++counts[2][(k >> 16) & 0xFFu];
        ++counts[3][(k >> 24) & 0xFFu];
        ++counts[4][(k >> 32) & 0xFFu];
        ++counts[5][(k >> 40) & 0xFFu];
        ++counts[6][(k >> 48) & 0xFFu];
        ++counts[7][(k >> 56) & 0xFFu];
    }
    return radixSort64(ws.edgeDKeysA.data(), ws.edgeDKeysB.data(), ws.crossA.data(), ws.crossB.data(), count, counts);
}

} // namespace derivean::ocean
