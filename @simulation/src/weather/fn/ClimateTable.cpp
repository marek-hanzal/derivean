#include "weather/fn/Climate.hpp"
#include "weather/fn/ClimateInternal.hpp"

#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/Frame.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "physics/constant/Earth.hpp"
#include "ocean/fn/Marine.hpp"
#include "weather/constant/Weather.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <mutex>
#include <numbers>
#include <vector>

namespace derivean::weather {
namespace {

double hydrostaticDatum(const ClimateContext& ctx, core::Workers* workers) {
    // The bulk atmospheric pressure is the weight per area at the actual
    // surface. Reduce the exponential profile to the height with that mean.
    // Fitzpatrick (2016), Eq. 13.8, credits/atmosphere.md.
    const grid::IcoGrid& grid = *ctx.grid;
    const int blockSize = grid.cells <= 8192 ? 256 : 1024;
    const int blocks = (grid.cells + blockSize - 1) / blockSize;
    // Use the same WeatherScaleHeight as hydrostatic station-pressure reduction (SphereQuery / Waves)
    // with exact::exp/exact::log so the area-weighted column pressure closes bulk mass to <1e-12.
    struct Integral { double weight{}, area{}; };
    std::vector<Integral> integrals(size_t(blocks), Integral{});
    const auto integrate = [&](int first, int last) {
        for (int block = first; block < last; ++block) {
            auto& piece = integrals[block];
            const int end = std::min(grid.cells, (block + 1) * blockSize);
            for (int cell = block * blockSize; cell < end; ++cell) {
                const double height = ocean::exposedSurfaceAt(ctx.ocean, ctx.topography.elevation, ctx.hydrology.freshwaterLevel, size_t(cell));
                piece.weight += grid.area[cell] * core::exact::exp(-height / WeatherScaleHeight);
                piece.area += grid.area[cell];
            }
        }
    };
    if (workers && grid.cells >= 1024 && blocks > 1) workers->parallelFor(blocks, integrate);
    else integrate(0, blocks);
    Integral total;
    for (const auto& piece : integrals) {
        total.weight += piece.weight;
        total.area += piece.area;
    }
    return total.area > 0.0 ? -WeatherScaleHeight * core::exact::log(total.weight / total.area) : 0.0;
}

} // namespace

// Held & Hou (1980), JAS 37(3), Eq. 18 & §3: Hadley cell poleward extent
// φ_H = sqrt(5 g H Δ_H / (3 Ω² R_p²)), bounded strictly by physical [0, π/2].
double hadleyLatitudeRad(double omega) {
    constexpr double EquatorPoleDeltaH = 1.0 / 3.0;
    const double w = std::max(1.0e-9, omega);
    const double arg = (5.0 * physics::Gravity * TroposphereDepthM * EquatorPoleDeltaH) /
                       (3.0 * w * w * geometry::PlanetRadius * geometry::PlanetRadius);
    return std::min(0.5 * std::numbers::pi, std::sqrt(arg));
}

// Maps |lat| continuously across Hadley [0, phi_H] -> [0, pi/2], Ferrel [phi_H, phi_F] -> [pi/2, pi],
// and Polar [phi_F, pi/2] -> [pi, 3*pi/2] (Peixoto & Oort 1992 Ch. 7; Held & Hou 1980).
double threeCellPhase(double absLat, double hadleyRad) {
    constexpr double HalfPi = 0.5 * std::numbers::pi;
    const double phiH = std::clamp(hadleyRad, 0.02, HalfPi);
    if (absLat <= phiH) return HalfPi * (absLat / phiH);
    const double phiF = 0.5 * (phiH + HalfPi);
    if (absLat <= phiF && phiF > phiH) return HalfPi + HalfPi * ((absLat - phiH) / (phiF - phiH));
    const double polarSpan = std::max(1.0e-6, HalfPi - phiF);
    return std::numbers::pi + HalfPi * std::clamp((absLat - phiF) / polarSpan, 0.0, 1.0);
}

// Three-cell surface wind direction (Peixoto & Oort 1992 Ch. 7; Holton & Hakim 2012 §5.3):
// Hadley trade easterlies (0..φ_H), Ferrel westerlies (φ_H..φ_F), and polar easterlies (φ_F..90°),
// with ~15° Ekman cross-isobaric deflection and smooth polar vanishing.
geometry::Vec3 beltWindDirection(geometry::Vec3 u, double hadleyRad) {
    constexpr double EkmanCrossIsobar = 0.25881904510252074; // sin(15°), Holton & Hakim (2012) §5.3
    const double lat = core::approx::asin(std::clamp(u.z, -1.0, 1.0));
    const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
    const geometry::SurfaceFrame f = geometry::geographicFrame(u);
    const double phase = threeCellPhase(std::abs(lat), hadleyRad);
    const double zonalRaw = phase <= 0.5 * std::numbers::pi ? -core::approx::cos(phase) : -core::approx::sin(2.0 * phase);
    const double zonal = zonalRaw * std::min(1.0, 2.0 * cosLat);
    const double merid = -EkmanCrossIsobar * core::approx::sin(2.0 * phase) * (lat >= 0.0 ? 1.0 : -1.0) * cosLat;
    const geometry::Vec3 v = f.first * zonal + f.second * merid;
    return length(v) > 1.0e-6 ? normalized(v) : (f.first * (zonalRaw >= 0.0 ? 1.0 : -1.0));
}

// Meridional vertical-convergence modulation (1 + 0.5 cos(2θ)) derived directly from the
// divergence of the three-cell meridional circulation (Held & Hou 1980; Peixoto & Oort 1992 Fig. 7.21):
// ITCZ ascent (+1.5 at θ=0), subtropical subsidence (0.5 at θ=π/2), polar-front storm-track ascent
// (+1.5 at θ=π), and polar subsidence (0.5 at θ=3π/2).
double zonalConvergenceFactor(double absSinLat, double hadleyRad) {
    const double absLat = core::approx::asin(std::clamp(absSinLat, 0.0, 1.0));
    const double phase = threeCellPhase(absLat, hadleyRad);
    return 1.0 + 0.5 * core::approx::cos(2.0 * phase);
}

std::shared_ptr<const StaticClimateTable> climateTableFor(const grid::IcoGrid& grid, double hadleyRad, core::Workers* workers) {
    static const double ModernHadleyRad = hadleyLatitudeRad(7.292115e-5);
    constexpr int ModernBucket = 80;
    constexpr double BucketStep = 0.02;
    const double safeHadley = std::clamp(hadleyRad, BucketStep, 0.5 * std::numbers::pi);
    const bool nearModern = std::abs(safeHadley - ModernHadleyRad) < 0.015;
    const int bucket = nearModern
        ? ModernBucket
        : std::clamp(int(std::lround(safeHadley / BucketStep)), 1, 79);
    const double tableHadley = nearModern
        ? ModernHadleyRad
        : std::min(0.5 * std::numbers::pi, BucketStep * double(bucket));

    // Bounded per-level cache: 1 pinned modern slot + 3-slot LRU for historical spin buckets.
    constexpr size_t MaxDynamicSlots = 3;
    struct LevelCache {
        std::shared_ptr<const StaticClimateTable> modern;
        struct Entry {
            int bucket = -1;
            uint64_t stamp = 0;
            std::shared_ptr<const StaticClimateTable> table;
        };
        std::array<Entry, MaxDynamicSlots> lru{};
    };
    static std::mutex tableMutex;
    static uint64_t lruClock = 0;
    static std::array<LevelCache, 8> caches;
    const size_t lvl = size_t(std::clamp(grid.level, 0, 7));
    {
        std::lock_guard<std::mutex> lock(tableMutex);
        auto& cache = caches[lvl];
        if (bucket == ModernBucket) {
            if (cache.modern) return cache.modern;
        } else {
            for (auto& e : cache.lru) {
                if (e.bucket == bucket && e.table) {
                    e.stamp = ++lruClock;
                    return e.table;
                }
            }
        }
    }

    auto tbl = std::make_shared<StaticClimateTable>();
    tbl->hadleyRad = tableHadley;
    const size_t n = size_t(grid.cells);
    tbl->tradeWind.resize(n);
    tbl->upwindSamples.resize(n * size_t(UpwindSteps));
    tbl->convergence.resize(n);
    const auto buildWinds = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const geometry::Vec3 u = grid.centre[i];
            tbl->tradeWind[i] = beltWindDirection(u, tableHadley);
            tbl->convergence[i] = zonalConvergenceFactor(std::abs(u.z), tableHadley);
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, buildWinds, 256);
    else buildWinds(0, grid.cells);

    const auto traceUpwind = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            geometry::Vec3 pos = grid.centre[size_t(c)];
            int32_t hint = int32_t(c);
            for (int step = 0; step < UpwindSteps; ++step) {
                const geometry::Vec3 wDir = tbl->tradeWind[size_t(hint)];
                pos = normalized(pos - wDir * UpwindStepRad);
                const grid::TriangleSample tri = grid::locateTriangleUnit(grid, pos, hint);
                hint = tri.v[0];
                tbl->upwindSamples[size_t(c) * size_t(UpwindSteps) + size_t(step)] = {
                    tri.v, {float(tri.w[0]), float(tri.w[1]), float(tri.w[2])}
                };
            }
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, traceUpwind, 256);
    else traceUpwind(0, grid.cells);

    std::lock_guard<std::mutex> lock(tableMutex);
    auto& cache = caches[lvl];
    if (bucket == ModernBucket) {
        if (!cache.modern) cache.modern = tbl;
        return cache.modern;
    }
    for (auto& e : cache.lru) {
        if (e.bucket == bucket && e.table) {
            e.stamp = ++lruClock;
            return e.table;
        }
    }
    auto* victim = &cache.lru[0];
    for (auto& e : cache.lru) {
        if (!e.table || e.stamp < victim->stamp) victim = &e;
    }
    victim->bucket = bucket;
    victim->stamp = ++lruClock;
    victim->table = tbl;
    return tbl;
}

void updateAtmosphericDatum(ClimateContext& ctx, core::Workers* workers) {
    ctx.climate.weatherDatumM = hydrostaticDatum(ctx, workers);
}

} // namespace derivean::weather
