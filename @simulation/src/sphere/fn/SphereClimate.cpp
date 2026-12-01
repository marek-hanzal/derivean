// Local atmosphere, terrain and ocean exchange share the same climate pass (395 lines).
#include "sphere/constant/Weather.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "core/fn/Exact.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "landscape/fn/Forcing.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereOcean.hpp"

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

struct StaticClimateTable {
    std::vector<Vec3> tradeWind;
    std::vector<TriangleSample> upwindSamples; // 10 samples per cell along tradeWind
    std::vector<double> itcz;
    std::vector<double> stormTrack;
    std::vector<double> subtropSubside;
};

const StaticClimateTable& staticClimateFor(const IcoGrid& grid) {
    static std::array<std::once_flag, 8> flags;
    static std::array<std::unique_ptr<StaticClimateTable>, 8> tables;
    const size_t lvl = size_t(std::clamp(grid.level, 0, 7));
    std::call_once(flags[lvl], [&] {
        auto tbl = std::make_unique<StaticClimateTable>();
        const size_t n = size_t(grid.cells);
        tbl->tradeWind.resize(n);
        tbl->upwindSamples.resize(n * 10);
        tbl->itcz.resize(n);
        tbl->stormTrack.resize(n);
        tbl->subtropSubside.resize(n);
        for (size_t i = 0; i < n; ++i) {
            const Vec3 u = grid.centre[i];
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
            const double lat = exact::asin(std::clamp(u.z, -1.0, 1.0));
            const SurfaceFrame f = geographicFrame(u);
            const double zonal = -exact::cos(lat * 4.0);
            const double merid = -0.32 * exact::sin(lat * 6.0) * cosLat;
            tbl->tradeWind[i] = normalized(f.first * zonal + f.second * merid);
            const double absSin = std::abs(u.z);
            const double a = absSin / 0.23;
            const double b = (absSin - 0.74) / 0.21;
            const double c = (absSin - 0.43) / 0.17;
            tbl->itcz[i] = 1.45 * exact::exp(-(a * a));
            tbl->stormTrack[i] = 0.72 * exact::exp(-(b * b));
            tbl->subtropSubside[i] = exact::exp(-(c * c));
        }
        constexpr double StepRad = 240000.0 / PlanetRadius;
        for (int c = 0; c < grid.cells; ++c) {
            Vec3 pos = grid.centre[size_t(c)];
            int32_t hint = int32_t(c);
            for (int step = 0; step < 10; ++step) {
                const Vec3 wDir = tbl->tradeWind[size_t(hint)];
                pos = normalized(pos - wDir * StepRad);
                const TriangleSample tri = locateTriangle(grid, pos, hint);
                hint = tri.v[0];
                tbl->upwindSamples[size_t(c) * 10 + size_t(step)] = tri;
            }
        }
        tables[lvl] = std::move(tbl);
    });
    return *tables[lvl];
}

double hydrostaticDatum(const SpherePlanet& planet, Workers* workers) {
    // The bulk atmospheric pressure is the weight per area at the actual
    // surface. Reduce the exponential profile to the height with that mean.
    // Fitzpatrick (2016), Eq. 13.8, credits/atmosphere.md.
    const IcoGrid& grid = *planet.grid;
    constexpr int blockSize = 2048;
    const int blocks = (grid.cells + blockSize - 1) / blockSize;
    struct Integral { double weight{}, area{}; };
    std::vector<Integral> integrals(size_t(blocks), Integral{});
    const auto integrate = [&](int first, int last) {
        for (int block = first; block < last; ++block) {
            auto& piece = integrals[block];
            const int end = std::min(grid.cells, (block + 1) * blockSize);
            for (int cell = block * blockSize; cell < end; ++cell) {
                const double height = sphereExposedSurfaceAt(planet, size_t(cell));
                piece.weight += grid.area[cell] * exact::exp(-height / WeatherScaleHeight);
                piece.area += grid.area[cell];
            }
        }
    };
    if (workers && grid.cells >= 8192 && blocks > 1) workers->parallelFor(blocks, integrate);
    else integrate(0, blocks);
    Integral total;
    for (const auto& piece : integrals) {
        total.weight += piece.weight;
        total.area += piece.area;
    }
    return total.area > 0.0 ? -WeatherScaleHeight * exact::log(total.weight / total.area) : 0.0;
}

void evaluateClimate(SpherePlanet& planet, const SpectralAir* air,
                     const std::vector<float>* oceanTemperature, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const bool hasWater = planet.surfaceWater > 0.0;
    const bool hasFreshwater = planet.freshwaterVolume > 0.0 && !planet.freshwaterLevel.empty();
    const double datum = weatherDatum(planet);

    const size_t nCells = size_t(grid.cells);
    const StaticClimateTable* staticTable = (grid.level >= 0 && grid.level <= 7) ? &staticClimateFor(grid) : nullptr;
    const bool useStaticUpwind = (air == nullptr) && (staticTable != nullptr);

    static const auto stepWeights = [] {
        std::array<double, 10> w{};
        for (int s = 0; s < 10; ++s) w[size_t(s)] = exact::exp(-double(s + 1) * 0.22);
        return w;
    }();
    static const double wTotalConst = [] {
        double s = 0.0;
        for (double w : stepWeights) s += w;
        return s;
    }();
    static const auto continentalityTable = [] {
        std::array<double, 11> t{};
        for (int s = 0; s <= 10; ++s) t[size_t(s)] = exact::exp(-double(s) * 240.0 / 1850.0);
        return t;
    }();

    struct ClimateWorkspace {
        std::vector<Vec3> cellWindDir;
        std::vector<double> cellRefSst;
        std::vector<double> cellMarineHead;
        std::vector<float> smoothTmp;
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
                        const Vec3 w = sampleSpectralAir(*air, u, 850.0).wind;
                        const double spd = length(w);
                        if (spd > 0.35) wDir = w * (1.0 / spd);
                    }
                    if (length(wDir) < 0.5) {
                        if (staticTable) {
                            wDir = staticTable->tradeWind[i];
                        } else {
                            const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
                            const double lat = exact::asin(std::clamp(u.z, -1.0, 1.0));
                            const SurfaceFrame f = geographicFrame(u);
                            wDir = normalized(f.first * (-exact::cos(lat * 4.0))
                                            + f.second * (-0.32 * exact::sin(lat * 6.0) * cosLat));
                        }
                    }
                    ws.cellWindDir[i] = wDir;
                }
            }
        };
        if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, buildWind, 2048);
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
                    TriangleSample tri;
                    if (useStaticUpwind) {
                        tri = staticTable->upwindSamples[i * 10 + size_t(step)];
                    } else {
                        const Vec3 wDir = ws.cellWindDir[size_t(hint)];
                        pos = normalized(pos - wDir * StepRad);
                        tri = locateTriangle(grid, pos, hint);
                        hint = tri.v[0];
                    }
                    const double upwindGround = sampleField(planet.elevation, tri);
                    double marineShare = 0.0, headSum = 0.0, sstAnomaly = 0.0, freshwaterRise = 0.0;
                    for (size_t k = 0; k < 3; ++k) {
                        const size_t cell = size_t(tri.v[k]);
                        if (hasFreshwater)
                            freshwaterRise += tri.w[k] * std::max(0.0, double(planet.freshwaterLevel[cell]) - planet.elevation[cell]);
                        const double head = ws.cellMarineHead[cell];
                        if (head == DryWaterLevel) continue;
                        marineShare += tri.w[k];
                        headSum += tri.w[k] * head;
                        if (oceanTemperature) sstAnomaly += tri.w[k] * ((*oceanTemperature)[cell] - ws.cellRefSst[cell]);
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
                const double zonal = 51.0 * (cosLat - std::numbers::pi / 4.0);
                const double localHeat = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[i];
                planet.temperature[i] = float(localHeat + zonal + maritimeShift + oceanAdvect - WeatherLapseRate * alt);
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
                    const double a = effAbsSin / 0.23;
                    const double b = (effAbsSin - 0.74) / 0.21;
                    const double cc = (effAbsSin - 0.43) / 0.17;
                    itcz = 1.45 * exact::exp(-(a * a));
                    stormTrack = 0.72 * exact::exp(-(b * b));
                    subtropSubside = exact::exp(-(cc * cc));
                    sstEvapScale = upwindSstAnom == 0.0 ? 1.0
                        : exact::exp(std::clamp(upwindSstAnom, -8.0, 8.0) * 0.055);
                }
                const double continentality = continentalityTable[size_t(landSteps)];
                const double upwindRelief = maxUpwindGround - sourceHead;
                const double localRelief = isWetMarine ? 0.0 : std::max(0.0, bed - sourceHead);
                const double rainShadow = upwindRelief > 850.0 ? exact::exp(-(upwindRelief - 850.0) / 1250.0) : 1.0;
                const double moistureSupply = (0.28 + 0.86 * oceanFetch * sstEvapScale * (0.45 + 0.55 * continentality)) * rainShadow;
                const double orographicLift = 0.46 * std::clamp(localRelief / 1800.0, 0.0, 1.0) * rainShadow * oceanFetch;
                const double dryPenalty = subtropSubside * (0.08 + 0.62 * (1.0 - oceanFetch * continentality));
                const double rain = (0.50 + itcz + stormTrack + orographicLift) * moistureSupply - dryPenalty;
                planet.precipitation[i] = float(std::clamp(rain, 0.05, 3.0));
            } else {
                planet.precipitation[i] = 0.0f;
            }

            const double hf = planet.felsic[i] / grid.area[i];
            const bool cont = hf >= 12000.0;
            const double recentMelt = (planet.time - double(planet.meltTime[i])) < 35.0 * Myr ? 0.024 : 0.0;
            const double g = ((cont ? 0.022 : 0.032) * (0.65 + 0.35 * planet.mantle.radiogenicHeat)) + recentMelt;
            planet.geotherm[i] = float(g);
            const double creepTemp = cont ? 623.0 : 873.0;
            const double surfT = std::min(580.0, double(planet.temperature[i]));
            planet.digFloor[i] = float(std::clamp((creepTemp - surfT) / std::max(0.01, g), 500.0, 38000.0));
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, evalClimate, 1024);
    else evalClimate(0, grid.cells);

    if (hasWater) {
        ws.smoothTmp.resize(nCells);
        for (int pass = 0; pass < 2; ++pass) {
            const auto smoothPass = [&](int begin, int end) {
                for (int c = begin; c < end; ++c) {
                    const uint8_t deg = grid.degree[size_t(c)];
                    double sum = 0.0;
                    for (uint8_t k = 0; k < deg; ++k) sum += double(planet.precipitation[size_t(grid.neighbors[size_t(c)][k])]);
                    ws.smoothTmp[size_t(c)] = float(0.58 * double(planet.precipitation[size_t(c)]) + 0.42 * (sum / double(deg)));
                }
            };
            if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, smoothPass, 4096);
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
        for (size_t i = 0; i < nCells; ++i) {
            const double sea = marineLevelAt(planet, i);
            const double fresh = hasFresh ? planet.freshwaterLevel[i] : DryWaterLevel;
            const float tK = planet.temperature[i];
            const bool wetMarine = sea != DryWaterLevel && sea > fresh;
            const bool wetFresh = !wetMarine && fresh > double(planet.elevation[i]);
            if (wetMarine) {
                if (tK > 271.35f) openEvapM3Yr += double(evaporativeDemand(tK - 273.15f)) * grid.area[i];
            } else if (wetFresh) {
                if (tK > 273.15f) openEvapM3Yr += double(evaporativeDemand(tK - 273.15f)) * grid.area[i];
            } else if (tK > 273.15f) {
                landRunoffM3Yr += double(runoffOf(planet.precipitation[i], tK - 273.15f)) * grid.area[i];
            }
        }
        if (openEvapM3Yr <= 0.0) {
            std::fill(planet.precipitation.begin(), planet.precipitation.end(), 0.0f);
        } else if (landRunoffM3Yr > openEvapM3Yr) {
            double lo = 0.0, hi = 1.0;
            for (int iter = 0; iter < 24; ++iter) {
                const double mid = 0.5 * (lo + hi);
                const float midScale = float(mid);
                double scaledRunoff = 0.0;
                for (size_t i = 0; i < nCells; ++i) {
                    const double sea = marineLevelAt(planet, i);
                    const double fresh = hasFresh ? planet.freshwaterLevel[i] : DryWaterLevel;
                    if (sea != DryWaterLevel || fresh > double(planet.elevation[i])) continue;
                    const float tK = planet.temperature[i];
                    if (tK > 273.15f)
                        scaledRunoff += double(runoffOf(planet.precipitation[i] * midScale, tK - 273.15f)) * grid.area[i];
                }
                if (scaledRunoff > openEvapM3Yr) hi = mid;
                else lo = mid;
            }
            const float scale = float(lo);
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
    for (size_t i = 0; i < planet.elevation.size(); ++i) {
        const double fresh = hasFreshwater ? planet.freshwaterLevel[i] : DryWaterLevel;
        const double sea = marineLevelAt(planet, i);
        const double temperature = planet.temperature[i];
        if ((sea > fresh && temperature > 271.35f) ||
            (fresh >= sea && fresh > planet.elevation[i] && temperature > 273.15f)) return;
    }
    std::fill(planet.precipitation.begin(), planet.precipitation.end(), 0.0f);
}

void finalizeSphereClimate(SpherePlanet& planet, const SpectralAir* air, Workers* workers) {
    solveSphereOcean(planet, air, workers);
    evaluateClimate(planet, air, &planet.seaSurfaceTemp, workers);
}

} // namespace derivean::sim
