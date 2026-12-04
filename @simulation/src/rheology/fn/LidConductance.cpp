#include "rheology/fn/LidConductance.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::rheology {
namespace {

constexpr int CellsPerBlock = 2048;
constexpr int FirstOctave = -10; // about 1 mm
constexpr int EndOctave = 23;   // beyond the planet radius
constexpr int BandCount = 3 + 4 * (EndOctave - FirstOctave);
constexpr float FirstBandDepthM = 1.0f / (1 << -FirstOctave);
constexpr float EndBandDepthM = float(1 << EndOctave);

struct BandTotal {
    double areaM2{};
    double depthAreaM3{};
};
using Histogram = std::array<BandTotal, BandCount>;

int bandOf(float depthM) {
    if (depthM == 0.0f) return 0;
    if (depthM < FirstBandDepthM) return 1;
    if (depthM >= EndBandDepthM) return BandCount - 1;

    // Extract IEEE-754 exponent and mantissa directly without libm frexp.
    // Within each octave, the quarter edges are 2^(1/4), 2^(2/4), and 2^(3/4).
    const uint32_t bits = std::bit_cast<uint32_t>(depthM);
    const int biasedExp = int((bits >> 23) & 0xFFu);
    const uint32_t mantissa = bits & 0x7FFFFFu;
    constexpr uint32_t Q1 = std::bit_cast<uint32_t>(1.189207115f) & 0x7FFFFFu;
    constexpr uint32_t Q2 = std::bit_cast<uint32_t>(1.414213562f) & 0x7FFFFFu;
    constexpr uint32_t Q3 = std::bit_cast<uint32_t>(1.681792831f) & 0x7FFFFFu;
    const int quarter = int(mantissa >= Q1) + int(mantissa >= Q2) + int(mantissa >= Q3);
    return 2 + 4 * (biasedExp - 127 - FirstOctave) + quarter;
}

} // namespace

double LidConductance::inverseMetres(double boundaryDepthM) const {
    double result = 0.0;
    for (const auto [depth, share] : bands) {
        // The solid lithosphere is the conductive upper part of the mantle thermal
        // boundary layer rather than a second full boundary layer in series
        // (Turcotte & Schubert 2014, §4.16; Solomatov 1995): thin or open columns
        // are bounded by the convective TBL thickness, while thicker lids govern
        // their own conductive resistance directly.
        result += share / std::max(boundaryDepthM, depth);
    }
    return result;
}

LidConductance lidConductance(const grid::IcoGrid* grid,
                              std::span<const float> solidLidM,
                              double fallbackDepthM,
                              core::Workers* workers) {
    const auto fallback = [&] {
        return LidConductance{{{std::max(0.0, fallbackDepthM), 1.0}}};
    };
    if (!grid || solidLidM.empty() || solidLidM.size() != grid->area.size())
        return fallback();

    const auto& areas = grid->area;
    const std::size_t cellCount = areas.size();
    const int blockCount = int((cellCount + CellsPerBlock - 1) / CellsPerBlock);
    std::vector<Histogram> blocks(static_cast<std::size_t>(blockCount));
    const auto build = [&](int begin, int end) {
        for (int block = begin; block < end; ++block) {
            auto& totals = blocks[std::size_t(block)];
            const std::size_t first = std::size_t(block) * CellsPerBlock;
            const std::size_t last = std::min(first + CellsPerBlock, cellCount);
            for (std::size_t i = first; i < last; ++i) {
                const double area = areas[i];
                if (!(area > 0.0)) continue;
                const float depth = std::max(0.0f, solidLidM[i]);
                auto& band = totals[std::size_t(bandOf(depth))];
                band.areaM2 += area;
                band.depthAreaM3 += area * depth;
            }
        }
    };
    if (workers && cellCount >= 8192 && blockCount > 1) workers->parallelFor(blockCount, build);
    else build(0, blockCount);

    // A worker owns each spatial block. Merge by block index so thread count
    // and completion order cannot change the floating-point reduction.
    Histogram totals{};
    for (const auto& block : blocks) {
        for (std::size_t i = 0; i < totals.size(); ++i) {
            totals[i].areaM2 += block[i].areaM2;
            totals[i].depthAreaM3 += block[i].depthAreaM3;
        }
    }
    double totalArea = 0.0;
    std::size_t occupied = 0;
    for (const auto& band : totals) {
        totalArea += band.areaM2;
        occupied += band.areaM2 > 0.0;
    }
    if (totalArea <= 0.0) return fallback();

    LidConductance result;
    result.bands.reserve(occupied);
    for (const auto [area, depthArea] : totals) {
        if (area > 0.0) result.bands.push_back({depthArea / area, area / totalArea});
    }
    return result;
}

double mobileLidShare(bool hasActiveLid, double rmsLidSpeedMPerYear, double peakLidSpeedMPerYear) {
    if (!hasActiveLid) return 1.0;
    // Area-weighted RMS lid speed governs the global mobile-to-stagnant lid transition
    // (rather than a single outlier cell peak velocity).
    const double speed = rmsLidSpeedMPerYear > 0.0 ? rmsLidSpeedMPerYear : peakLidSpeedMPerYear;
    const double t = std::clamp((speed - 0.001) / 0.009, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

} // namespace derivean::rheology
