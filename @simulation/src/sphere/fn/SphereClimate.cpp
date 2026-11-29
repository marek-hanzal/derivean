#include "sphere/fn/SphereSurface.hpp"
#include "core/fn/Exact.hpp"

#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereOcean.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::sim {

void finalizeSphereClimate(SpherePlanet& planet, const SpectralAir* air, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const double baseHeat = planet.surfaceKelvin > 360.0 ? planet.surfaceKelvin : 252.0;
    const bool hasOcean = planet.surfaceWater > 0.0;

    // Solve coupled wind-driven ocean gyres, Ekman upwelling & thermohaline SST/salinity on the wet basins first.
    solveSphereOcean(planet, air, workers);

    // Precompute unit wind direction and zonal reference SST once per cell (avoids 10x redundant lookups in fetch trace).
    const size_t nCells = size_t(grid.cells);
    std::vector<Vec3> cellWindDir(nCells);
    std::vector<double> cellRefSst(nCells, 271.35);
    const double sstBase = planet.surfaceKelvin > 360.0 ? planet.surfaceKelvin : 271.5;
    const double sstSpan = planet.surfaceKelvin > 360.0 ? 22.0 : 30.5;
    if (hasOcean) {
        const auto buildWind = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const Vec3 u = grid.centre[i];
                const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
                cellRefSst[i] = std::max(271.35, sstBase + sstSpan * exact::pow(cosLat, 1.15));
                Vec3 wDir{};
                if (air) {
                    const Vec3 w = sampleSpectralAir(*air, u, 850.0).wind;
                    const double spd = length(w);
                    if (spd > 0.35) wDir = w * (1.0 / spd);
                }
                if (length(wDir) < 0.5) {
                    const double lat = exact::asin(std::clamp(u.z, -1.0, 1.0));
                    const SurfaceFrame f = geographicFrame(u); // f.first = east, f.second = north
                    const double zonal = -exact::cos(lat * 4.0);
                    const double merid = -0.32 * exact::sin(lat * 6.0) * cosLat;
                    wDir = normalized(f.first * zonal + f.second * merid);
                }
                cellWindDir[i] = wDir;
            }
        };
        if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, buildWind, 2048);
        else buildWind(0, grid.cells);
    }
    double stepWeights[10];
    double wTotalConst = 0.0;
    for (int s = 0; s < 10; ++s) {
        stepWeights[s] = exact::exp(-double(s + 1) * 0.22);
        wTotalConst += stepWeights[s];
    }

    const auto evalClimate = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const Vec3 u = grid.centre[i];
            const double sinLat = u.z;
            const double cosLat = std::sqrt(std::max(0.0, 1.0 - sinLat * sinLat));
            const double absSin = std::abs(sinLat);
            const double alt = std::max(0.0, double(planet.elevation[i]) - planet.seaLevel);
            const double lavaBoost = double(planet.magmaShare[i]) * 950.0;

            // Trace 10 upwind steps (~240 km/step = ~2,400 km fetch) to compute real ocean moisture, continentality,
            // upwind ocean SST anomaly (warm western boundary currents vs cold upwelling), and orographic rain shadows.
            double oceanFetch = 0.0;
            double sstAnomSum = 0.0;
            double maxUpwindAlt = 0.0;
            double landDistKm = 0.0;
            if (hasOcean) {
                Vec3 pos = u;
                int32_t hint = int32_t(c);
                bool hitOcean = false;
                constexpr double StepRad = 240000.0 / PlanetRadius;
                for (int step = 0; step < 10; ++step) {
                    const Vec3 wDir = cellWindDir[size_t(hint)];
                    pos = normalized(pos - wDir * StepRad);
                    const TriangleSample tri = locateTriangle(grid, pos, hint);
                    hint = tri.v[0];
                    const double hRel = sampleField(planet.elevation, tri) - planet.seaLevel;
                    const double wt = stepWeights[step];
                    double oceanShare = 0.0;
                    for (size_t k = 0; k < 3; ++k)
                        oceanShare += tri.w[k] * double(planet.oceanWet[size_t(tri.v[k])]);
                    if (oceanShare > 0.5 && hRel <= 0.0) {
                        oceanFetch += wt;
                        const double posSst = sampleField(planet.seaSurfaceTemp, tri);
                        sstAnomSum += wt * (posSst - cellRefSst[size_t(hint)]);
                        hitOcean = true;
                    } else if (!hitOcean) {
                        landDistKm += 240.0;
                        maxUpwindAlt = std::max(maxUpwindAlt, hRel);
                    }
                }
                oceanFetch /= wTotalConst;
            }
            const double upwindSstAnom = (oceanFetch > 1e-4)
                ? std::clamp(sstAnomSum / (oceanFetch * wTotalConst), -10.0, 10.0)
                : 0.0;

            // Coupled ocean-driven temperature: wet ocean cells adopt simulated SST (gyres + upwelling + THC);
            // downwind land inherits upwind ocean SST anomaly + maritime moderation + -6.5 K/km lapse rate!
            const bool isWetOcean = hasOcean && planet.oceanWet.size() == nCells && planet.oceanWet[i];
            if (isWetOcean && planet.magmaShare[i] < 0.2f) {
                planet.temperature[i] = planet.seaSurfaceTemp[i];
            } else {
                const double maritimeShift = hasOcean ? (oceanFetch - 0.45) * (9.5 * absSin - 2.5) : 0.0;
                const double oceanAdvect = hasOcean ? (upwindSstAnom * (0.25 + 0.75 * oceanFetch)) : 0.0;
                planet.temperature[i] = float(baseHeat + 51.0 * cosLat + maritimeShift + oceanAdvect - 0.0065 * alt + lavaBoost);
            }

            if (hasOcean) {
                // Moist windward coasts & warm-current shores stay lush; cold upwelling coasts & rain shadows dry out.
                const double latWarp = 0.065 * fractalNoise3(planet.seed ^ 0x434c494dULL, u.x * 2.6, u.y * 2.6, u.z * 2.6, 2, 0.48)
                                     + 0.015 * std::clamp(upwindSstAnom, -6.0, 6.0);
                const double effAbsSin = std::clamp(absSin + latWarp, 0.0, 1.0);
                const double itcz = 1.45 * exact::exp(-exact::pow(effAbsSin / 0.23, 2.0));
                const double stormTrack = 0.72 * exact::exp(-exact::pow((effAbsSin - 0.74) / 0.21, 2.0));
                const double subtropSubside = exact::exp(-exact::pow((effAbsSin - 0.43) / 0.17, 2.0));
                const double continentality = exact::exp(-landDistKm / 1850.0);
                const double rainShadow = exact::exp(-std::max(0.0, maxUpwindAlt - 850.0) / 1250.0);
                // Clausius-Clapeyron evaporation modulation from upwind SST anomaly (cold upwelling suppresses coastal rain).
                const double sstEvapScale = exact::exp(std::clamp(upwindSstAnom, -8.0, 8.0) * 0.055);
                const double moistureSupply = (0.28 + 0.86 * oceanFetch * sstEvapScale * (0.45 + 0.55 * continentality)) * rainShadow;
                const double orographicLift = 0.46 * std::clamp(alt / 1800.0, 0.0, 1.0) * rainShadow * oceanFetch;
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

    // Smooth precipitation over IcoGrid neighbors (2 light diffusive passes) to remove discrete upwind-step
    // hex checkerboarding while preserving sharp orographic rain shadows & coastal gradients.
    if (hasOcean) {
        std::vector<float> tmp(nCells);
        for (int pass = 0; pass < 2; ++pass) {
            const auto smoothPass = [&](int begin, int end) {
                for (int c = begin; c < end; ++c) {
                    const uint8_t deg = grid.degree[size_t(c)];
                    double sum = 0.0;
                    for (uint8_t k = 0; k < deg; ++k) sum += double(planet.precipitation[size_t(grid.neighbors[size_t(c)][k])]);
                    tmp[size_t(c)] = float(0.58 * double(planet.precipitation[size_t(c)]) + 0.42 * (sum / double(deg)));
                }
            };
            if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, smoothPass, 4096);
            else smoothPass(0, grid.cells);
            planet.precipitation.swap(tmp);
        }
    }
}

} // namespace derivean::sim
