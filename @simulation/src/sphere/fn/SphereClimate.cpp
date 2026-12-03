// Local atmosphere, terrain and ocean exchange share the same climate pass (522 lines).
#include "sphere/constant/Weather.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/ApproxAngle.hpp"
#include "core/fn/RootFind.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "landscape/fn/Forcing.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/AirThermodynamics.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereOcean.hpp"
#include "sphere/fn/SphereProfile.hpp"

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

// Held & Hou (1980) Hadley cell meridional boundary latitude scales as φ_H ∝ Ω^(-1/2),
// narrowing tropical trade belts during Earth's fast-spinning 5–12 h early days.
double hadleyLatitudeRad(double omega) {
    constexpr double ModernOmega = 7.292115e-5;
    constexpr double ModernHadleyRad = std::numbers::pi / 6.0; // 30°
    const double ratio = ModernOmega / std::max(1.0e-6, omega);
    return std::clamp(ModernHadleyRad * std::sqrt(ratio), 0.21, 1.25); // ~12° .. 72°
}

Vec3 beltWindDirection(Vec3 u, double hadleyRad) {
    const double lat = approx::asin(std::clamp(u.z, -1.0, 1.0));
    const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
    const SurfaceFrame f = geographicFrame(u);
    // Align trade-easterlies (|lat| < φ_H) and mid-latitude westerlies (φ_H .. 3 φ_H),
    // transitioning smoothly to polar easterlies on rapidly rotating worlds (small φ_H).
    const double phase = std::min(1.85 * std::numbers::pi, std::abs(lat) * (0.5 * std::numbers::pi / hadleyRad));
    const double zonal = -approx::cos(phase);
    const double merid = -0.32 * approx::sin(phase * 1.5) * (lat >= 0.0 ? 1.0 : -1.0) * cosLat;
    return normalized(f.first * zonal + f.second * merid);
}

struct UpwindSample {
    std::array<int32_t, 3> v{};
    std::array<float, 3> w{};
};

struct StaticClimateTable {
    double hadleyRad = 0.0;
    std::vector<Vec3> tradeWind;
    std::vector<UpwindSample> upwindSamples; // 10 samples per cell along tradeWind (24 B/sample)
    std::vector<double> itcz;
    std::vector<double> stormTrack;
    std::vector<double> subtropSubside;
};

std::shared_ptr<const StaticClimateTable> climateTableFor(const IcoGrid& grid, double hadleyRad, Workers* workers) {
    constexpr int ModernBucket = 63;
    constexpr double BucketStep = 0.02;
    const bool nearModern = std::abs(hadleyRad - std::numbers::pi / 6.0) < 0.03;
    const int bucket = nearModern
        ? ModernBucket
        : std::clamp(int(std::lround((hadleyRad - 0.21) / BucketStep)), 0, 52);
    const double tableHadley = nearModern ? (std::numbers::pi / 6.0) : (0.21 + BucketStep * double(bucket));

    // Bounded per-level cache: 1 pinned modern slot + 3-slot LRU for historical spin buckets
    // (~47 MB worst-case at L6 instead of >1 GB for an unbounded 64-bucket table).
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
    tbl->upwindSamples.resize(n * 10);
    tbl->itcz.resize(n);
    tbl->stormTrack.resize(n);
    tbl->subtropSubside.resize(n);
    const double sinH = approx::sin(tableHadley);
    const double sinStorm = approx::sin(std::min(1.36, tableHadley + 0.38));
    const double invItcz = 1.0 / std::max(0.10, 0.46 * sinH);
    const double invSubtrop = 1.0 / std::max(0.08, 0.34 * sinH);
    const auto buildWinds = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const Vec3 u = grid.centre[i];
            tbl->tradeWind[i] = beltWindDirection(u, tableHadley);
            const double absSin = std::abs(u.z);
            const double a = absSin * invItcz;
            const double b = (absSin - sinStorm) * (1.0 / 0.21);
            const double cc = (absSin - sinH) * invSubtrop;
            tbl->itcz[i] = 1.45 * approx::exp(-(a * a));
            tbl->stormTrack[i] = 0.72 * approx::exp(-(b * b));
            tbl->subtropSubside[i] = approx::exp(-(cc * cc));
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, buildWinds, 256);
    else buildWinds(0, grid.cells);

    constexpr double StepRad = 240000.0 / PlanetRadius;
    const auto traceUpwind = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            Vec3 pos = grid.centre[size_t(c)];
            int32_t hint = int32_t(c);
            for (int step = 0; step < 10; ++step) {
                const Vec3 wDir = tbl->tradeWind[size_t(hint)];
                pos = normalized(pos - wDir * StepRad);
                const TriangleSample tri = locateTriangleUnit(grid, pos, hint);
                hint = tri.v[0];
                tbl->upwindSamples[size_t(c) * 10 + size_t(step)] = {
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

double hydrostaticDatum(const SpherePlanet& planet, Workers* workers) {
    // The bulk atmospheric pressure is the weight per area at the actual
    // surface. Reduce the exponential profile to the height with that mean.
    // Fitzpatrick (2016), Eq. 13.8, credits/atmosphere.md.
    const IcoGrid& grid = *planet.grid;
    const int blockSize = grid.cells <= 8192 ? 256 : 1024;
    const int blocks = (grid.cells + blockSize - 1) / blockSize;
    // State-dependent atmospheric scale height H = R_air * T / g from actual gas composition
    // instead of hardcoded modern Earth 8400 m (McBride et al. 2002; Ding & Pierrehumbert 2016).
    const AirColumnGas datumGas = airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    const double datumSurfP = std::max(1.0, planet.state.surfacePressurePa);
    const double datumSurfK = std::max(150.0, planet.surfaceKelvin);
    const auto datumThermo = airPointThermodynamics(datumGas, datumSurfP, datumSurfK, 0.0);
    const double scaleHeightM = std::clamp(datumThermo.gasConstantJkgK * datumSurfK / Gravity, 2'500.0, 80'000.0);
    struct Integral { double weight{}, area{}; };
    std::vector<Integral> integrals(size_t(blocks), Integral{});
    const auto integrate = [&](int first, int last) {
        for (int block = first; block < last; ++block) {
            auto& piece = integrals[block];
            const int end = std::min(grid.cells, (block + 1) * blockSize);
            for (int cell = block * blockSize; cell < end; ++cell) {
                const double height = sphereExposedSurfaceAt(planet, size_t(cell));
                piece.weight += grid.area[cell] * approx::exp(-height / scaleHeightM);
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
    return total.area > 0.0 ? -scaleHeightM * approx::log(total.weight / total.area) : 0.0;
}

void evaluateClimate(SpherePlanet& planet, const SpectralAir* air,
                     const std::vector<float>* oceanTemperature, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const bool hasWater = planet.surfaceWater > 0.0;
    const bool hasFreshwater = planet.freshwaterVolume > 0.0 && !planet.freshwaterLevel.empty();
    const double datum = weatherDatum(planet);
    // Atmospheric mixture thermodynamics (McBride et al. 2002; Ding & Pierrehumbert 2016, credits/atmosphere.md).
    const AirColumnGas airGas = airColumnGas({planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5});
    const double surfPa = std::max(1.0, planet.state.surfacePressurePa);
    const double surfK = std::max(150.0, planet.surfaceKelvin);
    const double vaporKgM2 = hasWater ? 0.65 * airSaturationVaporKgM2(airGas, surfPa, surfK) : 0.0;
    const auto airThermo = airPointThermodynamics(airGas, surfPa, surfK, std::isfinite(vaporKgM2) ? vaporKgM2 : 0.0);
    const double envLapse = hasWater
        ? std::fma(0.70, airThermo.pseudoadiabatKelvinPerM - airThermo.dryLapseKelvinPerM, airThermo.dryLapseKelvinPerM)
        : airThermo.dryLapseKelvinPerM;
    const double tropopauseK = planetTropopauseKelvin(planet);

    const size_t nCells = size_t(grid.cells);
    const double omega = planet.mantle.omega > 0.0 ? planet.mantle.omega : 7.292115e-5;
    const double hadleyRad = hadleyLatitudeRad(omega);
    const std::shared_ptr<const StaticClimateTable> climateTablePtr =
        (grid.level >= 0 && grid.level <= 7) ? climateTableFor(grid, hadleyRad, workers) : nullptr;
    const StaticClimateTable* staticTable = climateTablePtr.get();
    const double effHadleyRad = staticTable ? staticTable->hadleyRad : hadleyRad;
    const double sinHadley = approx::sin(effHadleyRad);
    const double sinStorm = approx::sin(std::min(1.36, effHadleyRad + 0.38));
    const bool useStaticUpwind = (air == nullptr) && (staticTable != nullptr);
    if (!useStaticUpwind) {
        if (SphereProfile* prof = activeSphereProfile())
            prof->dynamicUpwindSteps.fetch_add(1, std::memory_order_relaxed);
    }
    // Clausius-Clapeyron / radiative-convective hydrological intensity scaling (~+3.2%/K;
    // Held & Soden 2006; Allen & Ingram 2002), restoring positive runoff-temperature feedback.
    const double thermoPrecipScale = approx::exp(std::clamp(0.032 * (planet.surfaceKelvin - 288.0), -2.5, 2.2));
    const double tMarineFreeze = seawaterFreezeKelvin(planet.salinity);
    const double meridSpan = std::fma(std::clamp((planet.surfaceKelvin - 288.0) / 80.0, 0.0, 1.0), -12.0, 32.0);
    // Scale orographic barrier/condensation heights with local atmospheric scale height H / H_Earth.
    const double atmScaleHeightM = std::clamp(airThermo.gasConstantJkgK * surfK / Gravity, 2'500.0, 80'000.0);
    const double orographicScale = std::clamp(atmScaleHeightM / WeatherScaleHeight, 0.40, 3.0);

    static const auto stepWeights = [] {
        std::array<double, 10> w{};
        for (int s = 0; s < 10; ++s) w[size_t(s)] = approx::exp(-double(s + 1) * 0.22);
        return w;
    }();
    static const double wTotalConst = [] {
        double s = 0.0;
        for (double w : stepWeights) s += w;
        return s;
    }();
    static const auto continentalityTable = [] {
        std::array<double, 11> t{};
        for (int s = 0; s <= 10; ++s) t[size_t(s)] = approx::exp(-double(s) * 240.0 / 1850.0);
        return t;
    }();

    struct DryWarmCell {
        float precip;
        float demand;
        double area;
    };
    struct ClimateWorkspace {
        std::vector<Vec3> cellWindDir;
        std::vector<double> cellRefSst;
        std::vector<double> cellMarineHead;
        std::vector<float> smoothTmp;
        std::vector<DryWarmCell> dryWarm;
    };
    static thread_local ClimateWorkspace tlsWs;
    ClimateWorkspace& ws = tlsWs;

    ws.cellMarineHead.assign(nCells, DryWaterLevel);
    if (hasWater) {
        if (!useStaticUpwind) ws.cellWindDir.resize(nCells);
        if (oceanTemperature) ws.cellRefSst.resize(nCells);
        const auto buildWind = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const double head = marineLevelAt(planet, i);
                if (!hasFreshwater || head > planet.freshwaterLevel[i]) ws.cellMarineHead[i] = head;
                if (oceanTemperature) {
                    const Vec3 u = grid.centre[i];
                    const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
                    ws.cellRefSst[i] = equilibriumOceanSst(cosLat, planet.surfaceKelvin, planet.state.boilingKelvin, planet.salinity);
                }
                if (!useStaticUpwind) {
                    const Vec3 u = grid.centre[i];
                    Vec3 wDir{};
                    if (air) {
                        const Vec3 w = sampleSpectralAirWind(*air, u, 850.0);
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
            const Vec3 u = grid.centre[i];
            const double sinLat = u.z;
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - sinLat * sinLat));
            const double absSin = std::abs(sinLat);
            const double bed = planet.elevation[i];
            const double alt = bed - datum;
            const bool isWetMarine = ws.cellMarineHead[i] != DryWaterLevel;

            double oceanFetch = 0.0;
            double sstAnomSum = 0.0;
            double maxUpwindGround = -std::numeric_limits<double>::infinity();
            double sourceHead = datum;
            int landSteps = 0;
            if (hasWater) {
                Vec3 pos = u;
                int32_t hint = int32_t(c);
                bool hitOcean = false;
                constexpr double StepRad = 240000.0 / PlanetRadius;
                for (int step = 0; step < 10; ++step) {
                    UpwindSample sample;
                    if (useStaticUpwind) {
                        sample = staticTable->upwindSamples[i * 10 + size_t(step)];
                    } else {
                        const Vec3 wDir = ws.cellWindDir[size_t(hint)];
                        pos = normalized(pos - wDir * StepRad);
                        const TriangleSample tri = locateTriangleUnit(grid, pos, hint);
                        hint = tri.v[0];
                        sample = {tri.v, {float(tri.w[0]), float(tri.w[1]), float(tri.w[2])}};
                    }
                    const double upwindGround =
                        double(sample.w[0]) * planet.elevation[size_t(sample.v[0])]
                        + double(sample.w[1]) * planet.elevation[size_t(sample.v[1])]
                        + double(sample.w[2]) * planet.elevation[size_t(sample.v[2])];
                    double marineShare = 0.0, headSum = 0.0, sstAnomaly = 0.0, freshwaterRise = 0.0;
                    for (size_t k = 0; k < 3; ++k) {
                        const size_t cell = size_t(sample.v[k]);
                        const double wk = double(sample.w[k]);
                        if (hasFreshwater)
                            freshwaterRise += wk * std::max(0.0, double(planet.freshwaterLevel[cell]) - planet.elevation[cell]);
                        const double head = ws.cellMarineHead[cell];
                        if (head == DryWaterLevel) continue;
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

            if (isWetMarine) {
                planet.temperature[i] = oceanTemperature ? (*oceanTemperature)[i]
                    : float(equilibriumOceanSst(cosLat, planet.surfaceKelvin, planet.state.boilingKelvin, planet.salinity));
            } else {
                const double maritimeShift = hasWater ? (oceanFetch - 0.45) * (9.5 * absSin - 2.5) : 0.0;
                const double oceanAdvect = hasWater ? (upwindSstAnom * (0.25 + 0.75 * oceanFetch)) : 0.0;
                // Harmonized meridional temperature profile with ocean span (continental contrast ~1.15x ocean).
                const double zonal = 1.15 * meridSpan * (cosLat * cosLat - 2.0 / 3.0);
                const double localHeat = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[i];
                const double refK = localHeat + zonal + maritimeShift + oceanAdvect;
                planet.temperature[i] = float(airTemperatureAtHeight(refK, envLapse, alt, tropopauseK));
            }

            if (hasWater) {
                double itcz, stormTrack, subtropSubside, sstEvapScale;
                if (upwindSstAnom == 0.0 && staticTable) {
                    itcz = staticTable->itcz[i];
                    stormTrack = staticTable->stormTrack[i];
                    subtropSubside = staticTable->subtropSubside[i];
                    sstEvapScale = 1.0;
                } else {
                    const double latWarp = 0.015 * std::clamp(upwindSstAnom, -6.0, 6.0);
                    const double effAbsSin = std::clamp(absSin + latWarp, 0.0, 1.0);
                    const double a = effAbsSin / std::max(0.10, 0.46 * sinHadley);
                    const double b = (effAbsSin - sinStorm) / 0.21;
                    const double cc = (effAbsSin - sinHadley) / std::max(0.08, 0.34 * sinHadley);
                    itcz = 1.45 * approx::exp(-(a * a));
                    stormTrack = 0.72 * approx::exp(-(b * b));
                    subtropSubside = approx::exp(-(cc * cc));
                    sstEvapScale = upwindSstAnom == 0.0 ? 1.0
                        : approx::exp(std::clamp(upwindSstAnom, -8.0, 8.0) * 0.055);
                }
                const double continentality = continentalityTable[size_t(landSteps)];
                const double upwindRelief = maxUpwindGround - sourceHead;
                const double localRelief = isWetMarine ? 0.0 : std::max(0.0, bed - sourceHead);
                const double shadowOnsetM = 850.0 * orographicScale;
                const double shadowDecayM = 1250.0 * orographicScale;
                const double liftSatM = 1800.0 * orographicScale;
                const double rainShadow = upwindRelief > shadowOnsetM ? approx::exp(-(upwindRelief - shadowOnsetM) / shadowDecayM) : 1.0;
                const double moistureSupply = (0.28 + 0.86 * oceanFetch * sstEvapScale * (0.45 + 0.55 * continentality)) * rainShadow;
                const double orographicLift = 0.46 * std::clamp(localRelief / liftSatM, 0.0, 1.0) * rainShadow * oceanFetch;
                const double dryPenalty = subtropSubside * (0.08 + 0.62 * (1.0 - oceanFetch * continentality));
                const double baseRain = std::max(0.0, (0.50 + itcz + stormTrack + orographicLift) * moistureSupply - dryPenalty);
                const double rain = baseRain * thermoPrecipScale;
                planet.precipitation[i] = float(std::clamp(rain, 0.02 * thermoPrecipScale, 12.0));
            } else {
                planet.precipitation[i] = 0.0f;
            }
        }
    };
    if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, evalClimate, 256);
    else evalClimate(0, grid.cells);

    if (hasWater) {
        // Mesh-independent physical precipitation smoothing (L_smooth ~ 220 km): weight scales
        // with (L_smooth / h)² so L4/L5/L6 smooth over the same physical synoptic length.
        constexpr double PrecipSmoothLengthM = 220'000.0;
        const double h = std::max(1.0, grid.meanSpacing);
        const double smoothWeight = std::clamp(
            0.5 * (PrecipSmoothLengthM * PrecipSmoothLengthM) / (h * h), 0.05, 0.42);
        const double selfWeight = 1.0 - smoothWeight;
        ws.smoothTmp.resize(nCells);
        for (int pass = 0; pass < 2; ++pass) {
            const auto smoothPass = [&](int begin, int end) {
                for (int c = begin; c < end; ++c) {
                    const uint8_t deg = grid.degree[size_t(c)];
                    double sum = 0.0;
                    for (uint8_t k = 0; k < deg; ++k) sum += double(planet.precipitation[size_t(grid.neighbors[size_t(c)][k])]);
                    ws.smoothTmp[size_t(c)] = float(selfWeight * double(planet.precipitation[size_t(c)]) + smoothWeight * (sum / double(deg)));
                }
            };
            if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, smoothPass, 512);
            else smoothPass(0, grid.cells);
            planet.precipitation.swap(ws.smoothTmp);
        }
        // Global hydrological closure (Budyko 1974; Peixoto & Oort 1992): steady annual
        // land runoff cannot exceed available open-water potential evaporation across
        // unfrozen marine and freshwater surfaces. On ocean-rich planets this is slack
        // (scale = 1); on arid or single-basin planets it prevents unphysical runoff creation.
        const bool hasFresh = planet.freshwaterLevel.size() == nCells;
        double openEvapM3Yr = 0.0;
        double landRunoffM3Yr = 0.0;
        ws.dryWarm.clear();
        const auto runoffFromDemand = [](float rain, float demand) -> float {
            if (rain <= 1e-4f) return 0.0f;
            return rain * (StormShare + (1.0f - StormShare) * float(approx::exp(-double(demand) / double(rain))));
        };
        for (size_t i = 0; i < nCells; ++i) {
            const double fresh = hasFresh ? planet.freshwaterLevel[i] : DryWaterLevel;
            const float tK = planet.temperature[i];
            const bool wetMarine = ws.cellMarineHead[i] != DryWaterLevel;
            const bool wetFresh = !wetMarine && fresh > double(planet.elevation[i]);
            if (wetMarine) {
                if (double(tK) > tMarineFreeze) openEvapM3Yr += double(evaporativeDemand(tK - 273.15f)) * grid.area[i];
            } else if (wetFresh) {
                if (tK > 273.15f) openEvapM3Yr += double(evaporativeDemand(tK - 273.15f)) * grid.area[i];
            } else if (tK > 273.15f) {
                const float p = planet.precipitation[i];
                const float demand = evaporativeDemand(tK - 273.15f);
                const double a = grid.area[i];
                landRunoffM3Yr += double(runoffFromDemand(p, demand)) * a;
                if (p > 0.0f) ws.dryWarm.push_back({p, demand, a});
            }
        }
        if (openEvapM3Yr <= 0.0) {
            std::fill(planet.precipitation.begin(), planet.precipitation.end(), 0.0f);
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
            const double root = illinoisRoot(0.0, 1.0, openEvapM3Yr, openEvapM3Yr - landRunoffM3Yr,
                                             residual, 48, 1.0e-7);
            float scale = float(root);
            if (residual(double(scale)) < 0.0) scale = float(safeLo);
            for (float& p : planet.precipitation) p *= scale;
        }
    }
}

} // namespace

void updateSphereAtmosphericDatum(SpherePlanet& planet, Workers* workers) {
    planet.weatherDatumM = hydrostaticDatum(planet, workers);
}

void updateMeanSphereRain(SpherePlanet& planet, Workers* workers) {
    updateSphereAtmosphericDatum(planet, workers);
    evaluateClimate(planet, nullptr, nullptr, workers);
    if (planet.surfaceWater <= 0.0) return;
    const bool hasFreshwater = planet.freshwaterLevel.size() == planet.elevation.size();
    const double tMarineFreeze = std::clamp(273.15 - 0.054 * std::max(0.0, planet.salinity), 252.0, 273.15);
    for (size_t i = 0; i < planet.elevation.size(); ++i) {
        const double fresh = hasFreshwater ? planet.freshwaterLevel[i] : DryWaterLevel;
        const double sea = marineLevelAt(planet, i);
        const double temperature = planet.temperature[i];
        if ((sea > fresh && temperature > tMarineFreeze) ||
            (fresh >= sea && fresh > planet.elevation[i] && temperature > 273.15)) return;
    }
    std::fill(planet.precipitation.begin(), planet.precipitation.end(), 0.0f);
}

void finalizeSphereClimate(SpherePlanet& planet, const SpectralAir* air, Workers* workers) {
    solveSphereOcean(planet, air, workers);
    evaluateClimate(planet, air, &planet.seaSurfaceTemp, workers);
}

} // namespace derivean::sim
