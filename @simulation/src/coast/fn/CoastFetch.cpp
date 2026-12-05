#include "coast/fn/CoastInternal.hpp"

#include "coast/constant/CoastWaves.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxErf.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <mutex>
#include <numbers>
#include <unordered_map>

namespace derivean::coast {

const std::vector<FetchSegment>& cachedFetchSegments(const grid::IcoGrid& grid) {
    static std::mutex tableMutex;
    static std::unordered_map<int, std::unique_ptr<std::vector<FetchSegment>>> table;
    std::lock_guard<std::mutex> lock(tableMutex);
    auto& entry = table[grid.cells];
    if (!entry) {
        entry = std::make_unique<std::vector<FetchSegment>>();
        const double halfCircle = std::numbers::pi * geometry::PlanetRadius;
        // Nyquist sampling of the Voronoi grid (Δs = 0.5 h; Shannon 1949) resolves every
        // discrete island and strait represented on the mesh without arbitrary fixed cutoffs.
        const double step = 0.5 * grid.meanSpacing;
        entry->reserve(size_t(halfCircle / step) + 1);
        for (double distance = 0.0; distance < halfCircle;) {
            const double length = std::min(step, halfCircle - distance);
            double sine, cosine;
            core::exact::sincos((distance + 0.5 * length) / geometry::PlanetRadius, sine, cosine);
            entry->push_back({length, sine, cosine});
            distance += length;
        }
    }
    return *entry;
}

double traceFetch(const grid::IcoGrid& grid, const std::vector<MarineSurface>& sea,
                  const std::vector<FetchSegment>& segments, int cell, const WindWaves& waves) {
    const geometry::Vec3 start = grid.centre[cell];
    const double head = sea[cell].head;
    // Here even the fully developed sea is reached for wind speeds below the
    // upper exp(-12) tail. Longer fetch cannot change their wave height.
    const double reach = 12.0 * waves.windScaleSquared * FullSea * FullSea / FetchGrowth;
    double fetch = 0.0;
    int32_t hint = cell;
    for (const auto& segment : segments) {
        hint = grid::locateCellUnit(grid, start * segment.cosine - waves.heading * segment.sine, hint);
        if (sea[hint].head != head || sea[hint].open <= 0.0) break;
        fetch += sea[hint].open * segment.length;
        if (fetch >= reach) break;
    }
    return std::min(fetch, reach);
}

// Distant-basin ocean swell fetch traced away from a leeward shore face (Young 1999;
// Holthuijsen 2007). Requires open ocean beyond the Pierson & Moskowitz (1964) / JONSWAP
// (Hasselmann et al. 1973) fully developed wind-sea fetch F_PM = U² FullSea² / FetchGrowth
// and beyond the immediate coastal cell so enclosed bays do not generate synthetic swell.
double traceSwellFetch(const grid::IcoGrid& grid, const std::vector<MarineSurface>& sea,
                       const std::vector<FetchSegment>& segments, int offshoreCell,
                       const geometry::Vec3& onshoreNormal, double windScaleSquared) {
    const geometry::Vec3 start = grid.centre[offshoreCell];
    const double head = sea[offshoreCell].head;
    const double fullSeaFetch = windScaleSquared * FullSea * FullSea / FetchGrowth;
    const double reach = 12.0 * fullSeaFetch;
    double traveled = 0.0;
    double fetch = 0.0;
    int32_t hint = offshoreCell;
    for (const auto& segment : segments) {
        traveled += segment.length;
        hint = grid::locateCell(grid, start * segment.cosine - onshoreNormal * segment.sine, hint);
        if (sea[hint].head != head || sea[hint].open <= 0.0) break;
        if (traveled >= fullSeaFetch && hint != offshoreCell) {
            fetch += sea[hint].open * segment.length;
            if (fetch >= reach) break;
        }
    }
    return std::min(fetch, reach);
}

// Integrate E[max(H-Hc,0)] as the integral of P(H>h) between the rock
// threshold and the breaking height. For a Rayleigh U, U²/scale² is exponential.
// The deep-water fetch fit gives H <= sqrt(k F) U and H <= FullSea U².
// References: docs/credits/coasts.md, wave growth and wind speed frequencies.
double waveSurplus(const WindWaves& waves, double fetch, double critical, double breaking) {
    if (fetch <= 0.0 || breaking <= critical) return 0.0;
    const double growth = FetchGrowth * fetch;
    const double fullyDeveloped = FullSea * waves.windScaleSquared;
    const double transition = growth / FullSea;
    const double slowEnd = std::min(transition, breaking);
    double surplus = 0.0;
    if (slowEnd > critical)
        surplus = fullyDeveloped * core::approx::exp(-critical / fullyDeveloped) *
                  -core::approx::expm1((critical - slowEnd) / fullyDeveloped);
    const double fastBegin = std::max(transition, critical);
    if (breaking > fastBegin) {
        const double scale = std::sqrt(growth * waves.windScaleSquared);
        surplus += (std::sqrt(std::numbers::pi) * 0.5) * scale *
                   std::max(0.0, core::approx::erfc(fastBegin / scale) - core::approx::erfc(breaking / scale));
    }
    return surplus;
}

// Integrate dH/dx = -BedFriction * H^2 / h^2 (Waves.hpp) across an equilibrium rocky
// wave-cut shore platform (W_p ≈ 350 m, depth h_p ≈ 2 * SeaSwing; Trenhaile 2000;
// Sunamura 1992, credits/coasts.md). Strictly semigroup-invariant across dt subdivision.
double platformShelterFactor(double offshoreDepth) {
    constexpr double EquilibriumPlatformWidthM = 350.0;
    const double depth = std::clamp(std::min(offshoreDepth, 2.0 * double(SeaSwing)), 0.5, 4.0);
    const double breaking = double(Breaker) * depth;
    const double heightRatio = 1.0 / (1.0 + double(BedFriction) * EquilibriumPlatformWidthM * breaking / (depth * depth));
    return heightRatio * heightRatio;
}

} // namespace derivean::coast
