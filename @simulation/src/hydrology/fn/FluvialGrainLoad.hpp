#pragma once

#include <algorithm>
#include <array>
#include <cstddef>

namespace derivean::hydrology::detail {

// Four Wentworth (1922) clastic grain-size classes spanning the viscous Stokes,
// transitional, and turbulent Newton drag regimes of Ferguson & Church (2004) Eq. 4.
enum FluvialGrainClass : size_t {
    GrainClay = 0,   // D = 2 um (Stokes washload)
    GrainSilt = 1,   // D = 31.25 um (Wentworth 1/32 mm medium silt, upper Stokes)
    GrainSand = 2,   // D = 250 um (Wentworth 1/4 mm fine-medium sand, transitional drag)
    GrainGravel = 3, // D = 4 mm (Wentworth pebble/granule, turbulent Newton drag)
    GrainClassCount = 4,
};

inline constexpr std::array<double, GrainClassCount> GrainClassDiameterM{
    2.0e-6,        // Clay
    1.0 / 32000.0, // Silt (1/32 mm)
    2.5e-4,        // Sand (0.25 mm)
    4.0e-3,        // Gravel (4 mm)
};

// Source clastic grain-size partitions (clay, silt, sand, gravel; exact sum = 1.0):
// felsic bedrock yields more quartz sand/gravel than mafic basalt; re-entrained
// alluvial cover is finer than fresh bedrock; glacial till is poorly sorted;
// colluvial bedrock landsliding is coarse-enriched.
inline constexpr std::array<double, GrainClassCount> FelsicBedrockGrainShare{0.20, 0.45, 0.25, 0.10};
inline constexpr std::array<double, GrainClassCount> BasaltBedrockGrainShare{0.30, 0.45, 0.18, 0.07};
inline constexpr std::array<double, GrainClassCount> FelsicCoverGrainShare{0.25, 0.50, 0.20, 0.05};
inline constexpr std::array<double, GrainClassCount> BasaltCoverGrainShare{0.35, 0.45, 0.15, 0.05};
inline constexpr std::array<double, GrainClassCount> GlacialTillGrainShare{0.20, 0.40, 0.20, 0.20};
inline constexpr std::array<double, GrainClassCount> HillslopeRockGrainShare{0.10, 0.25, 0.35, 0.30};

struct SedimentLoad {
    std::array<double, GrainClassCount> felsic{};
    std::array<double, GrainClassCount> basalt{};

    [[nodiscard]] double totalFelsic() const noexcept {
        return felsic[0] + felsic[1] + felsic[2] + felsic[3];
    }
    [[nodiscard]] double totalBasalt() const noexcept {
        return basalt[0] + basalt[1] + basalt[2] + basalt[3];
    }
    [[nodiscard]] double total() const noexcept { return totalFelsic() + totalBasalt(); }
    [[nodiscard]] double felsicCoarse() const noexcept { return felsic[GrainSand] + felsic[GrainGravel]; }
    [[nodiscard]] double felsicFine() const noexcept { return felsic[GrainClay] + felsic[GrainSilt]; }
    [[nodiscard]] double basaltCoarse() const noexcept { return basalt[GrainSand] + basalt[GrainGravel]; }
    [[nodiscard]] double basaltFine() const noexcept { return basalt[GrainClay] + basalt[GrainSilt]; }

    SedimentLoad& operator+=(const SedimentLoad& o) noexcept {
        for (size_t c = 0; c < GrainClassCount; ++c) {
            felsic[c] += o.felsic[c];
            basalt[c] += o.basalt[c];
        }
        return *this;
    }
    SedimentLoad& operator-=(const SedimentLoad& o) noexcept {
        for (size_t c = 0; c < GrainClassCount; ++c) {
            felsic[c] -= o.felsic[c];
            basalt[c] -= o.basalt[c];
        }
        return *this;
    }
};

struct EntrainedLoad {
    SedimentLoad load{};
    double water{};
    double volume{};
};

// Partition a scalar rock volume across the 4 grain classes with exact mass conservation
// (sum == volume to machine epsilon by assigning the exact residual to the coarsest active class).
inline void addPartitionedGrain(std::array<double, GrainClassCount>& dst, double volume,
                                const std::array<double, GrainClassCount>& shares) noexcept {
    if (!(volume > 0.0)) return;
    size_t lastActive = GrainClassCount - 1;
    for (size_t c = GrainClassCount; c-- > 0;) {
        if (shares[c] > 0.0) { lastActive = c; break; }
    }
    double rem = volume;
    for (size_t c = 0; c < GrainClassCount; ++c) {
        if (c == lastActive || !(shares[c] > 0.0)) continue;
        const double part = std::min(rem, volume * shares[c]);
        dst[c] += part;
        rem -= part;
    }
    dst[lastActive] += std::max(0.0, rem);
}

inline SedimentLoad addLoad(const SedimentLoad& a, const SedimentLoad& b) noexcept {
    SedimentLoad out = a;
    out += b;
    return out;
}

inline SedimentLoad subtractLoad(const SedimentLoad& a, const SedimentLoad& b) noexcept {
    SedimentLoad out{};
    for (size_t c = 0; c < GrainClassCount; ++c) {
        out.felsic[c] = std::max(0.0, a.felsic[c] - b.felsic[c]);
        out.basalt[c] = std::max(0.0, a.basalt[c] - b.basalt[c]);
    }
    return out;
}

inline SedimentLoad scaleLoad(const SedimentLoad& s, double factor) noexcept {
    SedimentLoad out{};
    for (size_t c = 0; c < GrainClassCount; ++c) {
        out.felsic[c] = s.felsic[c] * factor;
        out.basalt[c] = s.basalt[c] * factor;
    }
    return out;
}

// Cap a candidate deposit `laid` so its bulk sediment volume does not exceed `capBulkVol`,
// retaining coarsest classes (gravel -> sand -> silt -> clay) first so finer grains bypass
// downstream when accommodation space is full.
template <class BulkVolFn>
inline SedimentLoad capDepositCoarseFirst(const SedimentLoad& laid, double capBulkVol,
                                          BulkVolFn bulkVolFn) noexcept {
    const double totalVol = bulkVolFn(laid.totalFelsic(), laid.totalBasalt());
    if (!(totalVol > capBulkVol) || !(totalVol > 0.0)) return laid;
    if (!(capBulkVol > 0.0)) return {};
    SedimentLoad kept{};
    double remCap = capBulkVol;
    for (size_t rev = GrainClassCount; rev-- > 0;) {
        const double cF = laid.felsic[rev];
        const double cB = laid.basalt[rev];
        const double cVol = bulkVolFn(cF, cB);
        if (!(cVol > 0.0)) continue;
        if (cVol <= remCap) {
            kept.felsic[rev] = cF;
            kept.basalt[rev] = cB;
            remCap -= cVol;
        } else {
            const double keep = remCap / cVol;
            kept.felsic[rev] = cF * keep;
            kept.basalt[rev] = cB * keep;
            break;
        }
    }
    return kept;
}

} // namespace derivean::hydrology::detail
