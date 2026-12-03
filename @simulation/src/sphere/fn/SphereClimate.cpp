// Local atmosphere, terrain and ocean exchange share the same climate pass (572 lines):
// Held & Hou (1980) Hadley cell, North (1975) P_2 temperature balance, Bolton (1980) / Emanuel (1994) /
// Ding & Pierrehumbert (2016) moist adiabat, Held & Soden (2006) / Trenberth (1998, 1999) / van der Ent
// et al. (2010) moisture budget, Roe (2005) / Smith & Barstad (2004) orographic condensation, and
// Rossby-radius finite-volume synoptic diffusion (Eady 1949; Holton & Hakim 2012).
#include "sphere/constant/Weather.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "profile/fn/StepProfile.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <mutex>
#include <numbers>
#include <vector>

namespace derivean::sim {
namespace {

constexpr double TroposphereDepthM = 10'000.0;        // m, troposphere scale depth H (Held & Hou 1980 §3; Holton & Hakim 2012)
constexpr double BruntVaisalaFreqS = 0.01;          // 1/s, standard tropospheric buoyancy frequency N (Holton & Hakim 2012 §2.7.2)
constexpr double MoistureResidenceSec = 9.0 * 86400.0; // s, atmospheric water-vapor residence time τ_q ≈ 9 days (Trenberth 1998 §3)
constexpr double MoistureTransportSpeedMs = 3.2;    // m/s, net synoptic moisture advection speed (Trenberth 1998 Fig. 6 -> L_q ≈ 2488 km)
constexpr double MoistureLengthM = MoistureTransportSpeedMs * MoistureResidenceSec;
constexpr int UpwindSteps = 10;
constexpr double UpwindStepRad = (MoistureLengthM / double(UpwindSteps)) / geometry::PlanetRadius;

// Held & Hou (1980), JAS 37(3), Eq. 18 & §3: Hadley cell poleward extent
// φ_H = sqrt(5 g H Δ_H / (3 Ω² R_p²)), bounded strictly by physical [0, π/2].
double hadleyLatitudeRad(double omega) {
    constexpr double EquatorPoleDeltaH = 1.0 / 3.0;
    const double w = std::max(1.0e-9, omega);
    const double arg = (5.0 * physics::Gravity * TroposphereDepthM * EquatorPoleDeltaH) /
                       (3.0 * w * w * geometry::PlanetRadius * geometry::PlanetRadius);
    return std::min(0.5 * std::numbers::pi, std::sqrt(arg));
}

// Three-cell surface wind direction (Peixoto & Oort 1992 Ch. 7; Holton & Hakim 2012 §5.3):
// Hadley trade easterlies (0..φ_H), mid-latitude westerlies (φ_H..3φ_H), polar easterlies,
// with ~15° Ekman boundary-layer cross-isobaric meridional convergence/divergence.
geometry::Vec3 beltWindDirection(geometry::Vec3 u, double hadleyRad) {
    constexpr double EkmanCrossIsobar = 0.25881904510252074; // sin(15°), Holton & Hakim (2012) §5.3
    const double lat = core::approx::asin(std::clamp(u.z, -1.0, 1.0));
    const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
    const geometry::SurfaceFrame f = geometry::geographicFrame(u);
    const double phase = std::min(2.0 * std::numbers::pi, std::abs(lat) * (0.5 * std::numbers::pi / hadleyRad));
    const double zonal = -core::approx::cos(phase);
    const double merid = -EkmanCrossIsobar * core::approx::sin(2.0 * phase) * (lat >= 0.0 ? 1.0 : -1.0) * cosLat;
    return normalized(f.first * zonal + f.second * merid);
}

// Meridional vertical-convergence modulation (1 + 0.5 cos(2θ)) derived directly from the
// divergence of the three-cell meridional circulation (Held & Hou 1980; Peixoto & Oort 1992 Fig. 7.21):
// ITCZ ascent (+1.5 at θ=0), subtropical subsidence (0.5 at θ=π/2), mid-latitude storm-track ascent
// (+1.5 at θ=π), and polar subsidence (0.5 at θ=3π/2).
double zonalConvergenceFactor(double absSinLat, double hadleyRad) {
    const double absLat = core::approx::asin(std::clamp(absSinLat, 0.0, 1.0));
    const double phase = std::min(2.0 * std::numbers::pi, absLat * (0.5 * std::numbers::pi / hadleyRad));
    return 1.0 + 0.5 * core::approx::cos(2.0 * phase);
}

struct UpwindSample {
    std::array<int32_t, 3> v{};
    std::array<float, 3> w{};
};

struct StaticClimateTable {
    double hadleyRad = 0.0;
    std::vector<geometry::Vec3> tradeWind;
    std::vector<UpwindSample> upwindSamples; // UpwindSteps samples per cell along tradeWind
    std::vector<double> convergence;
};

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

double hydrostaticDatum(const planet::Planet& planet, core::Workers* workers) {
    // The bulk atmospheric pressure is the weight per area at the actual
    // surface. Reduce the exponential profile to the height with that mean.
    // Fitzpatrick (2016), Eq. 13.8, credits/atmosphere.md.
    const grid::IcoGrid& grid = *planet.grid;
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
                const double height = ocean::exposedSurfaceAt(planet, size_t(cell));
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

void evaluateClimate(planet::Planet& planet, const SpectralAir* air,
                     const std::vector<float>* oceanTemperature, core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const bool hasWater = planet.ocean.surfaceWater > 0.0;
    const bool hasFreshwater = planet.hydrology.freshwaterVolume > 0.0 && !planet.hydrology.freshwaterLevel.empty();
    const double datum = weatherDatum(planet);
    // Atmospheric mixture thermodynamics (McBride et al. 2002; Bolton 1980; Emanuel 1994 §4.7;
    // Ding & Pierrehumbert 2016 Eq. 12, credits/atmosphere.md). Use global mean near-surface
    // relative humidity (0.77, Peixoto & Oort 1992 Table 12.1) and the physical moist adiabatic
    // lapse rate Γ_m(T, p) on wet worlds (dry adiabat Γ_d = g / c_p on dry worlds).
    constexpr double MeanSurfaceRH = 0.77; // Peixoto & Oort (1992) Table 12.1
    constexpr double WaterVaporGasR = 461.52; // J/(kg·K)
    constexpr double GlobalMeanPrecipMYr = 1.0; // m/yr (Trenberth 1998; Peixoto & Oort 1992 Table 7.2)
    constexpr double PrecipTempSensitivity = 0.032; // 1/K (+3.2%/K radiative-convective limit, Held & Soden 2006)
    constexpr double TerrestrialRecyclingShare = 0.40; // van der Ent et al. (2010), WRR 46, W09525
    const radiation::AirColumnGas airGas = radiation::airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    const double surfPa = std::max(1.0, planet.state.surfacePressurePa);
    const double surfK = std::max(150.0, planet.climate.surfaceKelvin);
    const double vaporKgM2 = hasWater ? MeanSurfaceRH * radiation::airSaturationVaporKgM2(airGas, surfPa, surfK) : 0.0;
    const auto airThermo = radiation::airPointThermodynamics(airGas, surfPa, surfK, std::isfinite(vaporKgM2) ? vaporKgM2 : 0.0);
    const double envLapse = hasWater ? airThermo.pseudoadiabatKelvinPerM : airThermo.dryLapseKelvinPerM;
    const double tropopauseK = planetTropopauseKelvin(planet);

    const size_t nCells = size_t(grid.cells);
    const double omega = planet.mantle.omega > 0.0 ? planet.mantle.omega : 7.292115e-5;
    const double hadleyRad = std::max(0.02, hadleyLatitudeRad(omega));
    const std::shared_ptr<const StaticClimateTable> climateTablePtr =
        (grid.level >= 0 && grid.level <= 7) ? climateTableFor(grid, hadleyRad, workers) : nullptr;
    const StaticClimateTable* staticTable = climateTablePtr.get();
    const double effHadleyRad = staticTable ? staticTable->hadleyRad : hadleyRad;
    const bool useStaticUpwind = (air == nullptr) && (staticTable != nullptr);
    if (!useStaticUpwind) {
        if (profile::StepProfile* prof = profile::activeProfile())
            prof->dynamicUpwindSteps.fetch_add(1, std::memory_order_relaxed);
    }
    // Clausius-Clapeyron radiative-convective hydrological intensity scaling (Held & Soden 2006;
    // Allen & Ingram 2002) and physical water-vapor scale height H_v = R_v T² / (L_v Γ)
    // (Roe 2005 Eq. 4; Smith & Barstad 2004 Eq. 4; Pierrehumbert 2010 §2.3.5).
    const double thermoPrecipScale = GlobalMeanPrecipMYr *
        core::approx::exp(std::clamp(PrecipTempSensitivity * (planet.climate.surfaceKelvin - 288.0), -2.5, 2.2));
    const double tMarineFreeze = radiation::seawaterFreezeKelvin(planet.ocean.salinity);
    const double atmScaleHeightM = std::clamp(airThermo.gasConstantJkgK * surfK / physics::Gravity, 2'500.0, 80'000.0);
    const double latentJkg = std::max(1.0, airThermo.phaseLatentJkg);
    const double vaporScaleHeightM = std::clamp(
        (WaterVaporGasR * surfK * surfK) / (latentJkg * std::max(1.0e-5, envLapse)),
        500.0, atmScaleHeightM);
    const double meanSatPa = std::max(1.0e-3, radiation::saturatedWaterPressurePa(std::clamp(surfK, 150.0, radiation::WaterCriticalKelvin - 1.0)));
    const double ccSlopePerK = std::clamp(latentJkg / (WaterVaporGasR * surfK * surfK), 0.0, 0.15);

    // Exponential moisture-survival kernel exp(-s / L_q) along the upwind trajectory of total
    // length L_q = U_q * τ_q (Trenberth 1998, 1999).
    static const auto stepWeights = [] {
        std::array<double, UpwindSteps> w{};
        for (int s = 0; s < UpwindSteps; ++s)
            w[size_t(s)] = core::approx::exp(-(double(s) + 0.5) / double(UpwindSteps));
        return w;
    }();
    static const double wTotalConst = [] {
        double s = 0.0;
        for (double w : stepWeights) s += w;
        return s;
    }();
    static const auto continentalityTable = [] {
        std::array<double, UpwindSteps + 1> t{};
        for (int s = 0; s <= UpwindSteps; ++s)
            t[size_t(s)] = core::approx::exp(-double(s) / double(UpwindSteps));
        return t;
    }();

    struct DryWarmCell {
        float precip;
        float demand;
        double area;
    };
    struct ClimateWorkspace {
        std::vector<geometry::Vec3> cellWindDir;
        std::vector<double> cellRefSst;
        std::vector<double> cellMarineHead;
        std::vector<float> smoothTmp;
        std::vector<DryWarmCell> dryWarm;
    };
    static thread_local ClimateWorkspace tlsWs;
    ClimateWorkspace& ws = tlsWs;

    ws.cellMarineHead.assign(nCells, ocean::DryWaterLevel);
    if (hasWater) {
        if (!useStaticUpwind) ws.cellWindDir.resize(nCells);
        if (oceanTemperature) ws.cellRefSst.resize(nCells);
        const auto buildWind = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const double head = ocean::marineLevelAt(planet, i);
                if (!hasFreshwater || head > planet.hydrology.freshwaterLevel[i]) ws.cellMarineHead[i] = head;
                if (oceanTemperature) {
                    const geometry::Vec3 u = grid.centre[i];
                    const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
                    ws.cellRefSst[i] = ocean::equilibriumOceanSst(cosLat, planet.climate.surfaceKelvin, planet.state.boilingKelvin, planet.ocean.salinity);
                }
                if (!useStaticUpwind) {
                    const geometry::Vec3 u = grid.centre[i];
                    geometry::Vec3 wDir{};
                    if (air) {
                        const geometry::Vec3 w = sampleSpectralAirWind(*air, u, 850.0);
                        const double spd = length(w);
                        if (spd > 0.35) wDir = w * (1.0 / spd);
                    }
                    if (length(wDir) < 0.5) {
                        if (staticTable) wDir = staticTable->tradeWind[i];
                        else wDir = beltWindDirection(u, hadleyRad);
                    }
                    ws.cellWindDir[i] = wDir;
                }
            }
        };
        if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, buildWind, 256);
        else buildWind(0, grid.cells);
    }

    const auto evalClimate = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const geometry::Vec3 u = grid.centre[i];
            const double sinLat = u.z;
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - sinLat * sinLat));
            const double absSin = std::abs(sinLat);
            const double bed = planet.topography.elevation[i];
            const double alt = bed - datum;
            const bool isWetMarine = ws.cellMarineHead[i] != ocean::DryWaterLevel;

            double oceanFetch = 0.0;
            double sstAnomSum = 0.0;
            double maxUpwindGround = -std::numeric_limits<double>::infinity();
            double sourceHead = datum;
            int landSteps = 0;
            if (hasWater) {
                geometry::Vec3 pos = u;
                int32_t hint = int32_t(c);
                bool hitOcean = false;
                for (int step = 0; step < UpwindSteps; ++step) {
                    UpwindSample sample;
                    if (useStaticUpwind) {
                        sample = staticTable->upwindSamples[i * size_t(UpwindSteps) + size_t(step)];
                    } else {
                        const geometry::Vec3 wDir = ws.cellWindDir[size_t(hint)];
                        pos = normalized(pos - wDir * UpwindStepRad);
                        const grid::TriangleSample tri = grid::locateTriangleUnit(grid, pos, hint);
                        hint = tri.v[0];
                        sample = {tri.v, {float(tri.w[0]), float(tri.w[1]), float(tri.w[2])}};
                    }
                    const double upwindGround =
                        double(sample.w[0]) * planet.topography.elevation[size_t(sample.v[0])]
                        + double(sample.w[1]) * planet.topography.elevation[size_t(sample.v[1])]
                        + double(sample.w[2]) * planet.topography.elevation[size_t(sample.v[2])];
                    double marineShare = 0.0, headSum = 0.0, sstAnomaly = 0.0, freshwaterRise = 0.0;
                    for (size_t k = 0; k < 3; ++k) {
                        const size_t cell = size_t(sample.v[k]);
                        const double wk = double(sample.w[k]);
                        if (hasFreshwater)
                            freshwaterRise += wk * std::max(0.0, double(planet.hydrology.freshwaterLevel[cell]) - planet.topography.elevation[cell]);
                        const double head = ws.cellMarineHead[cell];
                        if (head == ocean::DryWaterLevel) continue;
                        marineShare += wk;
                        headSum += wk * head;
                        if (oceanTemperature) sstAnomaly += wk * ((*oceanTemperature)[cell] - ws.cellRefSst[cell]);
                    }
                    if (marineShare > 0.5) {
                        const double head = headSum / marineShare;
                        if (head > upwindGround + freshwaterRise) {
                            if (!hitOcean) sourceHead = head;
                            oceanFetch += stepWeights[size_t(step)];
                            if (oceanTemperature) sstAnomSum += stepWeights[size_t(step)] * sstAnomaly / marineShare;
                            hitOcean = true;
                            continue;
                        }
                    }
                    if (!hitOcean) {
                        ++landSteps;
                        maxUpwindGround = std::max(maxUpwindGround, upwindGround);
                    }
                }
                oceanFetch /= wTotalConst;
            }
            const double upwindSstAnom = (oceanTemperature && oceanFetch > 1e-4)
                ? std::clamp(sstAnomSum / (oceanFetch * wTotalConst), -10.0, 10.0)
                : 0.0;

            // North (1975) P_2(sin phi) meridional temperature profile (zero area-weighted global mean).
            const double zonalK = ocean::oceanTemperatureForInsolation(cosLat, planet.climate.surfaceKelvin);
            if (isWetMarine) {
                planet.climate.temperature[i] = oceanTemperature ? (*oceanTemperature)[i]
                    : float(ocean::equilibriumOceanSst(cosLat, planet.climate.surfaceKelvin, planet.state.boilingKelvin, planet.ocean.salinity));
            } else {
                const double oceanAdvect = hasWater ? (oceanFetch * upwindSstAnom) : 0.0;
                const double refK = zonalK + planet.state.surfaceThermalResponse * planet.mantleTemp[i] + oceanAdvect;
                planet.climate.temperature[i] = float(radiation::airTemperatureAtHeight(refK, envLapse, alt, tropopauseK));
            }

            if (hasWater) {
                // Atmospheric moisture-budget precipitation (Held & Soden 2006; Trenberth 1998, 1999;
                // van der Ent et al. 2010; Roe 2005; Smith & Barstad 2004):
                //   P = P_mean(T) * sqrt(e_s(T_zonal) / e_s(T_mean)) * C_cell(phi) * M_supply * F_orog
                const double circFactor = staticTable ? staticTable->convergence[i]
                                                      : zonalConvergenceFactor(absSin, effHadleyRad);
                const double localSatPa = std::max(1.0e-3, radiation::saturatedWaterPressurePa(
                    std::clamp(zonalK, 150.0, radiation::WaterCriticalKelvin - 1.0)));
                const double zonalMoistureScale = std::sqrt(localSatPa / meanSatPa);
                const double sstEvapScale = upwindSstAnom == 0.0 ? 1.0
                    : core::approx::exp(0.5 * ccSlopePerK * std::clamp(upwindSstAnom, -10.0, 10.0));
                const double continentality = continentalityTable[size_t(landSteps)];
                const double upwindRelief = std::max(0.0, maxUpwindGround - sourceHead);
                const double localRelief = isWetMarine ? 0.0 : std::max(0.0, bed - sourceHead);
                // Exponential column-vapor rainout over upwind barriers and adiabatic condensation on
                // windward slopes using water-vapor scale height H_v (Roe 2005; Smith & Barstad 2004).
                const double rainShadow = upwindRelief > 0.0 ? core::approx::exp(-upwindRelief / vaporScaleHeightM) : 1.0;
                const double moistureSupply = isWetMarine
                    ? sstEvapScale
                    : ((1.0 - TerrestrialRecyclingShare) * oceanFetch * sstEvapScale
                       + TerrestrialRecyclingShare * continentality) * rainShadow;
                const double orographicFactor = isWetMarine
                    ? 1.0
                    : (1.0 + (-core::approx::expm1(-localRelief / vaporScaleHeightM)) * oceanFetch);
                const double rain = thermoPrecipScale * zonalMoistureScale * circFactor
                    * moistureSupply * orographicFactor;
                planet.climate.precipitation[i] = float(std::max(0.0, rain));
            } else {
                planet.climate.precipitation[i] = 0.0f;
            }
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalClimate, 256);
    else evalClimate(0, grid.cells);

    if (hasWater) {
        // Mesh-independent area-conservative finite-volume synoptic diffusion over frontal scale
        // sigma = L_R / (2 pi) from the first baroclinic Rossby deformation radius L_R = N H / f_45
        // (Eady 1949; Holton & Hakim 2012 §2.7.2 & §6.4). Substepped by exact CFL (dtau * diag <= 0.40)
        // so L4/L5/L6 integrate identical diffusion time tau = 0.5 sigma^2 without hitting any stencil clamp.
        const double fMid = std::numbers::sqrt2 * omega; // 2 * omega * sin(45°)
        const double rossbyRadiusM = (BruntVaisalaFreqS * TroposphereDepthM) / std::max(1.0e-7, fMid);
        const double frontalSigmaM = std::min(rossbyRadiusM / (2.0 * std::numbers::pi), 0.04 * geometry::PlanetRadius);
        const double tauTotal = 0.5 * frontalSigmaM * frontalSigmaM;
        double maxDiag = 0.0;
        for (int c = 0; c < grid.cells; ++c) {
            const size_t i = size_t(c);
            double wSum = 0.0;
            for (uint8_t k = 0; k < grid.degree[i]; ++k)
                wSum += grid.edges[size_t(grid.cellEdges[i][k])].weight;
            maxDiag = std::max(maxDiag, wSum / std::max(grid.area[i], 1.0));
        }
        const int nPasses = maxDiag > 0.0 ? std::clamp(int(std::ceil(2.5 * tauTotal * maxDiag)), 1, 16) : 1;
        const double dtau = maxDiag > 0.0 ? std::min(tauTotal / double(nPasses), 0.45 / maxDiag) : 0.0;
        ws.smoothTmp.resize(nCells);
        for (int pass = 0; pass < nPasses; ++pass) {
            const auto smoothPass = [&](int begin, int end) {
                for (int c = begin; c < end; ++c) {
                    const size_t i = size_t(c);
                    const double pSelf = double(planet.climate.precipitation[i]);
                    double fluxSum = 0.0;
                    for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                        const size_t nb = size_t(grid.neighbors[i][k]);
                        const double w = grid.edges[size_t(grid.cellEdges[i][k])].weight;
                        fluxSum += w * (double(planet.climate.precipitation[nb]) - pSelf);
                    }
                    ws.smoothTmp[i] = float(std::max(0.0, pSelf + (dtau / std::max(grid.area[i], 1.0)) * fluxSum));
                }
            };
            if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, smoothPass, 512);
            else smoothPass(0, grid.cells);
            planet.climate.precipitation.swap(ws.smoothTmp);
        }
        // Global hydrological closure (Budyko 1974; Peixoto & Oort 1992): steady annual
        // land runoff cannot exceed available open-water potential evaporation across
        // unfrozen marine and freshwater surfaces. On ocean-rich planets this is slack
        // (scale = 1); on arid or single-basin planets it prevents unphysical runoff creation.
        const bool hasFresh = planet.hydrology.freshwaterLevel.size() == nCells;
        double openEvapM3Yr = 0.0;
        double landRunoffM3Yr = 0.0;
        ws.dryWarm.clear();
        const auto runoffFromDemand = [](float rain, float demand) -> float {
            if (rain <= 1e-4f) return 0.0f;
            return rain * (hydrology::StormShare + (1.0f - hydrology::StormShare) * float(core::approx::exp(-double(demand) / double(rain))));
        };
        for (size_t i = 0; i < nCells; ++i) {
            const double fresh = hasFresh ? planet.hydrology.freshwaterLevel[i] : ocean::DryWaterLevel;
            const float tK = planet.climate.temperature[i];
            const bool wetMarine = ws.cellMarineHead[i] != ocean::DryWaterLevel;
            const bool wetFresh = !wetMarine && fresh > double(planet.topography.elevation[i]);
            if (wetMarine) {
                if (double(tK) > tMarineFreeze) openEvapM3Yr += double(hydrology::evaporativeDemand(tK - 273.15f)) * grid.area[i];
            } else if (wetFresh) {
                if (tK > 273.15f) openEvapM3Yr += double(hydrology::evaporativeDemand(tK - 273.15f)) * grid.area[i];
            } else if (tK > 273.15f) {
                const float p = planet.climate.precipitation[i];
                const float demand = hydrology::evaporativeDemand(tK - 273.15f);
                const double a = grid.area[i];
                landRunoffM3Yr += double(runoffFromDemand(p, demand)) * a;
                if (p > 0.0f) ws.dryWarm.push_back({p, demand, a});
            }
        }
        if (openEvapM3Yr <= 0.0) {
            std::fill(planet.climate.precipitation.begin(), planet.climate.precipitation.end(), 0.0f);
        } else if (landRunoffM3Yr > openEvapM3Yr) {
            double safeLo = 0.0;
            const auto residual = [&](double s) {
                const float midScale = float(s);
                double scaledRunoff = 0.0;
                for (const auto& cell : ws.dryWarm)
                    scaledRunoff += double(runoffFromDemand(cell.precip * midScale, cell.demand)) * cell.area;
                const double diff = openEvapM3Yr - scaledRunoff;
                if (diff >= 0.0 && s > safeLo) safeLo = s;
                return diff;
            };
            const double root = core::illinoisRoot(0.0, 1.0, openEvapM3Yr, openEvapM3Yr - landRunoffM3Yr,
                                             residual, 48, 1.0e-7);
            float scale = float(root);
            if (residual(double(scale)) < 0.0) scale = float(safeLo);
            for (float& p : planet.climate.precipitation) p *= scale;
        }
    }
}

} // namespace

void updateSphereAtmosphericDatum(planet::Planet& planet, core::Workers* workers) {
    planet.climate.weatherDatumM = hydrostaticDatum(planet, workers);
}

void updateMeanSphereRain(planet::Planet& planet, core::Workers* workers) {
    updateSphereAtmosphericDatum(planet, workers);
    evaluateClimate(planet, nullptr, nullptr, workers);
    if (planet.ocean.surfaceWater <= 0.0) return;
    const bool hasFreshwater = planet.hydrology.freshwaterLevel.size() == planet.topography.elevation.size();
    const double tMarineFreeze = radiation::seawaterFreezeKelvin(planet.ocean.salinity);
    for (size_t i = 0; i < planet.topography.elevation.size(); ++i) {
        const double fresh = hasFreshwater ? planet.hydrology.freshwaterLevel[i] : ocean::DryWaterLevel;
        const double sea = ocean::marineLevelAt(planet, i);
        const double temperature = planet.climate.temperature[i];
        if ((sea > fresh && temperature > tMarineFreeze) ||
            (fresh >= sea && fresh > planet.topography.elevation[i] && temperature > 273.15)) return;
    }
    std::fill(planet.climate.precipitation.begin(), planet.climate.precipitation.end(), 0.0f);
}

void finalizeSphereClimate(planet::Planet& planet, const SpectralAir* air, core::Workers* workers) {
    std::vector<geometry::Vec3> wind850;
    if (air && planet.grid && planet.topography.elevation.size() == size_t(planet.grid->cells)) {
        const auto& grid = *planet.grid;
        const size_t n = size_t(grid.cells);
        wind850.resize(n);
        const auto sampleWind = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                if (ocean::marineWetAt(planet, size_t(c)))
                    wind850[size_t(c)] = sampleSpectralAirWind(*air, grid.centre[size_t(c)], 850.0);
            }
        };
        if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, sampleWind, 256);
        else sampleWind(0, grid.cells);
    }
    ocean::solveOcean(planet, wind850, workers);
    evaluateClimate(planet, air, &planet.ocean.seaSurfaceTemp, workers);
}

} // namespace derivean::sim
