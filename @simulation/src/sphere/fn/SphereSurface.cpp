// Cohesive surface isostasy, Priority-Flood fluvial erosion, sea-level volume closure & upwind climate (~322 lines).
#include "sphere/fn/SphereSurface.hpp"

#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <queue>
#include <utility>

namespace derivean::sim {
namespace {

constexpr double BasaltDensity = 2990.0;      // kg/m³ oceanic basalt/gabbro
constexpr double FelsicDensity = 2835.0;      // kg/m³ whole-crust continental average (Christensen & Mooney 1995)
constexpr double SedimentDensity = 2550.0;    // kg/m³
constexpr double ReferenceDatum = -5800.0;    // m baseline reference depth
constexpr double SpreadStart = 26500.0;       // m craton/orogen gravitational spreading onset (Molnar & Lyon-Caen 1988)
constexpr double SpreadRange = 12000.0;

} // namespace

void updateSphereElevation(SpherePlanet& planet) {
    const IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;
    for (int32_t c = 0; c < n; ++c) {
        const size_t i = size_t(c);
        const double invA = 1.0 / grid.area[i];
        const double hf = planet.felsic[i] * invA;
        const double hb = planet.basalt[i] * invA;
        const double hs = planet.sediment[i] * invA;
        const double total = hf + hb + hs;
        planet.crust[i] = float(total);

        // Airy isostasy: buoyant felsic/sediment float high; dense ageing basalt subsides thermally.
        const double buoyF = hf * (MantleDensity - FelsicDensity) / MantleDensity;
        const double buoyB = hb * (MantleDensity - BasaltDensity) / MantleDensity;
        const double buoyS = hs * (MantleDensity - SedimentDensity) / MantleDensity;
        const double oceanShare = std::clamp(1.0 - hf / 14000.0, 0.0, 1.0);
        // Parsons-Sclater oceanic thermal subsidence with sqrt(crustAge) up to 180 Myr.
        const double ageMyr = std::clamp(double(planet.crustAge[i]) / Myr, 0.0, 180.0);
        const double subsidence = 2400.0 * std::sqrt(ageMyr / 180.0) * oceanShare;
        // Subduction slab flexure bends convergent oceanic lithosphere down into deep trenches (-1.5..-3 km).
        const double conv = std::max(0.0, -double(planet.divergence[i]));
        const double trench = 2600.0 * std::clamp(conv * 2.2e7, 0.0, 1.0) * oceanShare;
        // Dynamic topography from mantle thermal buoyancy (~1.8 m/K).
        const double dynTopo = 1.8 * double(planet.mantleTemp[i]);

        planet.elevation[i] = float(ReferenceDatum + buoyF + buoyB + buoyS - subsidence - trench + dynTopo);
    }
}

void spreadSphereCrust(SpherePlanet& planet, double dtYears) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double rate = std::clamp(dtYears / (22.0 * Myr), 0.0, 1.0);
    std::vector<double> df(n, 0.0);
    for (int pass = 0; pass < 6; ++pass) {
        std::fill(df.begin(), df.end(), 0.0);
        for (const IcoEdge& e : grid.edges) {
            const size_t il = size_t(e.left), ir = size_t(e.right);
            const double fl = planet.felsic[il] / grid.area[il];
            const double fr = planet.felsic[ir] / grid.area[ir];
            const double ex = std::clamp((std::max(fl, fr) - SpreadStart) / SpreadRange, 0.0, 1.0);
            if (ex <= 0.0) continue;
            const double minArea = std::min(grid.area[il], grid.area[ir]);
            const double flux = 0.55 * rate * ex * std::min(e.weight * minArea, 0.25 * minArea) * (fl - fr);
            const double clamped = flux > 0 ? std::min(flux, 0.14 * planet.felsic[il]) : -std::min(-flux, 0.14 * planet.felsic[ir]);
            df[il] -= clamped;
            df[ir] += clamped;
        }
        for (size_t i = 0; i < n; ++i) planet.felsic[i] = std::max(0.0, planet.felsic[i] + df[i]);
    }
}

// Physical global fluvial hydrology & stream-power erosion on S² (Priority-Flood + drainage accumulation +
// K * Q^0.45 * S bedrock incision + conservative downstream delta & continental-shelf sediment deposition).
void erodeSphereSurface(SpherePlanet& planet, double dtYears) {
    if (planet.surfaceWater <= 0.0 || dtYears <= 0.0) return;
    const IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;
    const float sea = float(planet.seaLevel);

    // 1. Priority-Flood from all ocean cells builds a cycle-free drainage tree reaching the sea from every land cell.
    using Entry = std::pair<float, int32_t>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> pq;
    std::vector<uint8_t> visited(size_t(n), 0);
    std::vector<int32_t> downstream(size_t(n), -1);
    std::vector<int32_t> order;
    order.reserve(size_t(n));

    for (int32_t c = 0; c < n; ++c) {
        if (planet.elevation[size_t(c)] <= sea) {
            visited[size_t(c)] = 1;
            pq.push({planet.elevation[size_t(c)], c});
        }
    }
    if (pq.empty()) return;

    while (!pq.empty()) {
        const auto [h, cur] = pq.top();
        pq.pop();
        order.push_back(cur);
        const uint8_t deg = grid.degree[size_t(cur)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t nb = grid.neighbors[size_t(cur)][k];
            if (visited[size_t(nb)]) continue;
            visited[size_t(nb)] = 1;
            downstream[size_t(nb)] = cur;
            pq.push({std::max(h, planet.elevation[size_t(nb)]), nb});
        }
    }

    // 2. Accumulate river discharge Q (m³/yr) upstream -> downstream from physical latitude precipitation.
    std::vector<double> discharge(size_t(n), 0.0);
    for (int32_t c = 0; c < n; ++c) {
        const size_t i = size_t(c);
        if (planet.elevation[i] <= sea) continue;
        const double sinLat = grid.centre[i].z;
        const double cosLat = std::sqrt(std::max(0.0, 1.0 - sinLat * sinLat));
        const double rain = 0.35 + 1.5 * std::pow(cosLat, 3.0) + 0.55 * std::exp(-std::pow((std::abs(sinLat) - 0.72) / 0.16, 2.0));
        discharge[i] = rain * grid.area[i];
    }
    for (int idx = int(order.size()) - 1; idx >= 0; --idx) {
        const int32_t c = order[size_t(idx)];
        const int32_t dn = downstream[size_t(c)];
        if (dn >= 0 && planet.elevation[size_t(c)] > sea) discharge[size_t(dn)] += discharge[size_t(c)];
    }

    // 3. Stream-power bedrock incision + conservative downstream sediment transport into coastal plains & shelves.
    std::vector<double> sedLoad(size_t(n), 0.0);
    const double dtMyr = dtYears / Myr;
    for (int idx = int(order.size()) - 1; idx >= 0; --idx) {
        const int32_t c = order[size_t(idx)];
        const size_t i = size_t(c);
        const int32_t dn = downstream[i];
        if (dn < 0) {
            if (sedLoad[i] > 0.0) {
                planet.sediment[i] += sedLoad[i];
                planet.ledger.deposited += sedLoad[i];
            }
            continue;
        }
        const size_t j = size_t(dn);
        if (planet.elevation[i] <= sea) {
            // River meets ocean: deposit sediment load onto continental shelf / submarine delta fan.
            if (sedLoad[i] > 0.0) {
                const double settle = 0.75 * sedLoad[i];
                planet.sediment[i] += settle;
                planet.ledger.deposited += settle;
                sedLoad[j] += sedLoad[i] - settle;
            }
            continue;
        }

        const double drop = std::max(0.0, double(planet.elevation[i]) - std::max(double(sea), double(planet.elevation[j])));
        const double dist = std::max(1e3, length(grid.centre[j] - grid.centre[i]) * PlanetRadius);
        const double slope = drop / dist;
        const double qNorm = std::pow(std::max(0.0, discharge[i]) / 1e11, 0.45);
        const double hAvail = (planet.felsic[i] + planet.sediment[i]) / grid.area[i];
        // Stream-power incision + gentle hillslope denudation, preserving 5-7 km active orogenic belts.
        const double incise = (11.0 * qNorm * slope * 1000.0 + 0.0045 * drop) * dtMyr;
        const double depth = std::min({incise, drop * 0.35, hAvail * 0.14});
        const double vol = depth * grid.area[i];
        const double fromSed = std::min(planet.sediment[i], vol);
        const double fromFels = std::min(planet.felsic[i], vol - fromSed);
        planet.sediment[i] -= fromSed;
        planet.felsic[i] -= fromFels;
        const double eroded = fromSed + fromFels;
        planet.ledger.eroded += eroded;

        const double carry = sedLoad[i] + eroded;
        // Alluvial plain deposition where slope flattens near sea level; steep canyons carry sediment onward.
        const double capacity = std::clamp(slope * 450.0, 0.15, 0.92);
        const double settle = carry * (1.0 - capacity);
        planet.sediment[i] += settle;
        planet.ledger.deposited += settle;
        sedLoad[j] += carry - settle;
    }
}

void finalizeSphereClimate(SpherePlanet& planet) {
    const IcoGrid& grid = *planet.grid;
    const double baseHeat = planet.surfaceKelvin > 360.0 ? planet.surfaceKelvin : 252.0;
    const bool hasOcean = planet.surfaceWater > 0.0;

    // Physical 3-cell atmospheric wind direction on S² (trade easterlies, mid-latitude westerlies, polar easterlies).
    const auto prevailingWind = [](Vec3 u) -> Vec3 {
        const double sinL = u.z;
        const double absSin = std::abs(sinL);
        const SurfaceFrame f = geographicFrame(u);   // f.first = east, f.second = north
        // Smooth transition between tropical trades (<30°), mid-latitude westerlies (30-62°), polar easterlies (>62°).
        const double zonal = -std::cos(std::clamp(absSin, 0.0, 1.0) * 3.14159265358979 * 1.48);
        // Hadley/Ferrel meridional convergence toward ITCZ & polar front.
        const double merid = -0.32 * std::sin(sinL * 3.14159265358979 * 2.1);
        return normalized(f.first * zonal + f.second * merid);
    };

    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const Vec3 u = grid.centre[i];
        const double sinLat = u.z;
        const double cosLat = std::sqrt(std::max(0.0, 1.0 - sinLat * sinLat));
        const double absSin = std::abs(sinLat);
        const double alt = std::max(0.0, double(planet.elevation[i]) - planet.seaLevel);
        const double lavaBoost = double(planet.magmaShare[i]) * 950.0;

        // Trace 10 upwind steps (~240 km/step = ~2,400 km fetch) to compute real ocean moisture, continentality
        // and orographic mountain rain shadows (zero horizontal "izolačka" desert bands!).
        double oceanFetch = 0.0;
        double maxUpwindAlt = 0.0;
        double landDistKm = 0.0;
        double wTotal = 0.0;
        if (hasOcean) {
            Vec3 pos = u;
            int32_t hint = c;
            bool hitOcean = false;
            constexpr double StepRad = 240000.0 / PlanetRadius;
            for (int step = 1; step <= 10; ++step) {
                const Vec3 wDir = prevailingWind(pos);
                pos = normalized(pos - wDir * StepRad);
                hint = locateCell(grid, pos, hint);
                const double hRel = double(planet.elevation[size_t(hint)]) - planet.seaLevel;
                const double wt = std::exp(-double(step) * 0.22);
                wTotal += wt;
                if (hRel <= 0.0) {
                    oceanFetch += wt;
                    hitOcean = true;
                } else {
                    if (!hitOcean) {
                        landDistKm += 240.0;
                        maxUpwindAlt = std::max(maxUpwindAlt, hRel);
                    } else {
                        maxUpwindAlt = std::max(maxUpwindAlt, hRel * 0.65);
                    }
                }
            }
            if (wTotal > 0.0) oceanFetch /= wTotal;
        }

        // Maritime thermal moderation: onshore ocean winds warm temperate coasts (+4.5 K) while deep interiors cool.
        const double maritimeShift = hasOcean ? (oceanFetch - 0.45) * (6.0 * absSin - 2.0) : 0.0;
        // Real Earth surface air temperature + physical -6.5 K/km atmospheric lapse rate!
        planet.temperature[i] = float(baseHeat + 51.0 * cosLat + maritimeShift - 0.0065 * alt + lavaBoost);

        if (hasOcean) {
            // Moist windward coasts & islands stay lush green even at 25° latitude (China/India/Florida/Brazil);
            // leeward mountain rain shadows (Atacama/Gobi) & deep continental interiors (Sahara/Outback) dry out!
            const double itcz = 1.45 * std::exp(-std::pow(absSin / 0.22, 2.0));
            const double stormTrack = 0.72 * std::exp(-std::pow((absSin - 0.74) / 0.20, 2.0));
            const double subtropSubside = std::exp(-std::pow((absSin - 0.43) / 0.16, 2.0));
            const double continentality = std::exp(-landDistKm / 1850.0);
            const double rainShadow = std::exp(-std::max(0.0, maxUpwindAlt - 850.0) / 1250.0);
            const double moistureSupply = (0.28 + 0.86 * oceanFetch * (0.45 + 0.55 * continentality)) * rainShadow;
            const double orographicLift = 0.46 * std::clamp(alt / 1800.0, 0.0, 1.0) * rainShadow * oceanFetch;
            // Subtropical subsidence strongly dries leeward/interior continents (Sahara/Outback/Atacama) while
            // maritime windward coasts & islands stay lush green!
            const double dryPenalty = subtropSubside * (0.10 + 0.58 * (1.0 - oceanFetch * continentality));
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
}

void solveSphereSeaLevel(SpherePlanet& planet) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    if (planet.surfaceWater <= 0.0 || n == 0) {
        planet.seaLevel = -1e5;
        return;
    }
    std::vector<int32_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int32_t a, int32_t b) {
        const float ha = planet.elevation[size_t(a)], hb = planet.elevation[size_t(b)];
        return ha != hb ? ha < hb : a < b;
    });
    double areaBelow = 0, weighted = 0;
    planet.seaLevel = planet.elevation[size_t(order[0])];
    for (size_t i = 0; i < n; ++i) {
        const double h = planet.elevation[size_t(order[i])], a = grid.area[size_t(order[i])];
        areaBelow += a;
        weighted += a * h;
        const double nextH = i + 1 < n ? double(planet.elevation[size_t(order[i + 1])]) : 1e30;
        if (areaBelow * nextH - weighted >= planet.surfaceWater) {
            planet.seaLevel = (planet.surfaceWater + weighted) / areaBelow;
            return;
        }
    }
}

double budgetError(const SpherePlanet& planet) {
    double felsic = planet.ledger.interiorFelsic;
    double basalt = planet.ledger.interiorBasalt;
    for (size_t i = 0; i < planet.felsic.size(); ++i) {
        felsic += planet.felsic[i] + planet.sediment[i];
        basalt += planet.basalt[i];
    }
    const double ef = planet.ledger.initialFelsic > 0 ? std::abs(felsic - planet.ledger.initialFelsic) / planet.ledger.initialFelsic : 0;
    const double eb = planet.ledger.initialBasalt > 0 ? std::abs(basalt - planet.ledger.initialBasalt) / planet.ledger.initialBasalt : 0;
    return std::max(ef, eb);
}

} // namespace derivean::sim
