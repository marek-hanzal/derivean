// Local atmosphere, terrain and ocean exchange share the same climate pass (260 lines).
#include "sphere/constant/Weather.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "core/fn/Exact.hpp"

#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereOcean.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::sim {
namespace {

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
    if (workers && blocks > 1) workers->parallelFor(blocks, integrate);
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

    // Cache local water heads and reference SST for the repeated fetch samples.
    const size_t nCells = size_t(grid.cells);
    std::vector<Vec3> cellWindDir(nCells);
    std::vector<double> cellRefSst(nCells, 271.35);
    std::vector<double> cellMarineHead(nCells, DryWaterLevel);
    if (hasWater) {
        const auto buildWind = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const Vec3 u = grid.centre[i];
                const double cosLat = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
                const double head = marineLevelAt(planet, i);
                if (!hasFreshwater || head > planet.freshwaterLevel[i]) cellMarineHead[i] = head;
                if (oceanTemperature) cellRefSst[i] = equilibriumOceanSst(cosLat, planet.surfaceKelvin, planet.state.boilingKelvin);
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
            const double bed = planet.elevation[i];
            const double alt = bed - datum;
            const bool isWetMarine = cellMarineHead[i] != DryWaterLevel;

            // Trace 10 upwind steps (~240 km/step = ~2,400 km fetch) to compute real ocean moisture, continentality,
            // upwind ocean SST anomaly (warm western boundary currents vs cold upwelling), and orographic rain shadows.
            double oceanFetch = 0.0;
            double sstAnomSum = 0.0;
            double maxUpwindGround = -std::numeric_limits<double>::infinity();
            double sourceHead = datum;
            double landDistKm = 0.0;
            if (hasWater) {
                Vec3 pos = u;
                int32_t hint = int32_t(c);
                bool hitOcean = false;
                constexpr double StepRad = 240000.0 / PlanetRadius;
                for (int step = 0; step < 10; ++step) {
                    const Vec3 wDir = cellWindDir[size_t(hint)];
                    pos = normalized(pos - wDir * StepRad);
                    const TriangleSample tri = locateTriangle(grid, pos, hint);
                    hint = tri.v[0];
                    const double upwindGround = sampleField(planet.elevation, tri);
                    double marineShare = 0.0, headSum = 0.0, sstAnomaly = 0.0, freshwaterRise = 0.0;
                    for (size_t k = 0; k < 3; ++k) {
                        const size_t cell = size_t(tri.v[k]);
                        if (hasFreshwater)
                            freshwaterRise += tri.w[k] * std::max(0.0, double(planet.freshwaterLevel[cell]) - planet.elevation[cell]);
                        const double head = cellMarineHead[cell];
                        if (head == DryWaterLevel) continue;
                        marineShare += tri.w[k];
                        headSum += tri.w[k] * head;
                        if (oceanTemperature) sstAnomaly += tri.w[k] * ((*oceanTemperature)[cell] - cellRefSst[cell]);
                    }
                    if (marineShare > 0.5) {
                        const double head = headSum / marineShare;
                        if (head > upwindGround + freshwaterRise) {
                            if (!hitOcean) sourceHead = head;
                            oceanFetch += stepWeights[step];
                            sstAnomSum += stepWeights[step] * sstAnomaly / marineShare;
                            hitOcean = true;
                            continue;
                        }
                    }
                    if (!hitOcean) {
                        landDistKm += 240.0;
                        maxUpwindGround = std::max(maxUpwindGround, upwindGround);
                    }
                }
                oceanFetch /= wTotalConst;
            }
            const double upwindSstAnom = (oceanFetch > 1e-4)
                ? std::clamp(sstAnomSum / (oceanFetch * wTotalConst), -10.0, 10.0)
                : 0.0;

            // Coupled ocean-driven temperature: wet ocean cells adopt simulated SST (gyres + upwelling + THC);
            // downwind land inherits upwind ocean SST anomaly + maritime moderation + -6.5 K/km lapse rate!
            if (isWetMarine) {
                planet.temperature[i] = oceanTemperature ? (*oceanTemperature)[i]
                    : float(equilibriumOceanSst(cosLat, planet.surfaceKelvin, planet.state.boilingKelvin));
            } else {
                const double maritimeShift = hasWater ? (oceanFetch - 0.45) * (9.5 * absSin - 2.5) : 0.0;
                const double oceanAdvect = hasWater ? (upwindSstAnom * (0.25 + 0.75 * oceanFetch)) : 0.0;
                const double zonal = 51.0 * (cosLat - std::numbers::pi / 4.0);
                const double localHeat = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[i];
                planet.temperature[i] = float(localHeat + zonal + maritimeShift + oceanAdvect - WeatherLapseRate * alt);
            }

            if (hasWater) {
                // Moist windward coasts & warm-current shores stay lush; cold upwelling coasts & rain shadows dry out.
                // ITCZ shifts solely from physical upwind ocean SST anomalies (no procedural noise warp).
                const double latWarp = 0.015 * std::clamp(upwindSstAnom, -6.0, 6.0);
                const double effAbsSin = std::clamp(absSin + latWarp, 0.0, 1.0);
                const double itcz = 1.45 * exact::exp(-exact::pow(effAbsSin / 0.23, 2.0));
                const double stormTrack = 0.72 * exact::exp(-exact::pow((effAbsSin - 0.74) / 0.21, 2.0));
                const double subtropSubside = exact::exp(-exact::pow((effAbsSin - 0.43) / 0.17, 2.0));
                const double continentality = exact::exp(-landDistKm / 1850.0);
                // The moist air comes from the nearest upwind marine surface.
                const double upwindRelief = maxUpwindGround - sourceHead;
                const double localRelief = isWetMarine ? 0.0 : std::max(0.0, bed - sourceHead);
                const double rainShadow = exact::exp(-std::max(0.0, upwindRelief - 850.0) / 1250.0);
                // Clausius-Clapeyron evaporation modulation from upwind SST anomaly (cold upwelling suppresses coastal rain).
                const double sstEvapScale = exact::exp(std::clamp(upwindSstAnom, -8.0, 8.0) * 0.055);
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

    // Smooth precipitation over IcoGrid neighbors (2 light diffusive passes) to remove discrete upwind-step
    // hex checkerboarding while preserving sharp orographic rain shadows & coastal gradients.
    if (hasWater) {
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
    // The annual land and rock budgets get liquid rain from exposed water.
    // They do not model sublimation or transport from a seasonal ice layer.
    std::fill(planet.precipitation.begin(), planet.precipitation.end(), 0.0f);
}

void finalizeSphereClimate(SpherePlanet& planet, const SpectralAir* air, Workers* workers) {
    solveSphereOcean(planet, air, workers);
    evaluateClimate(planet, air, &planet.seaSurfaceTemp, workers);
}

} // namespace derivean::sim
