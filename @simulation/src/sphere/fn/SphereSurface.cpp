// Cohesive surface isostasy, smooth vertex gradients, Priority-Flood fluvial erosion & freshwater storage, sea-level volume
// closure & upwind climate (~738 lines).
#include "sphere/fn/SphereSurface.hpp"

#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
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
        // Subduction slab flexure bends convergent lithosphere down into deep trenches (-2.0..-3.6 km).
        const double conv = std::max(0.0, -double(planet.divergence[i]));
        const double trench = 3400.0 * std::clamp(conv * 2.4e7, 0.0, 1.0) * (0.35 + 0.65 * oceanShare);
        // Extensional lithospheric necking drops continental rift grabens (-400..-1450 m, including sub-sea rifts!).
        const double divPos = std::max(0.0, double(planet.divergence[i]));
        const double riftFlex = 1450.0 * std::clamp(divPos * 2.2e7, 0.0, 1.0) * (1.0 - 0.75 * oceanShare);
        // Dynamic topography from mantle thermal buoyancy (~1.8 m/K).
        const double dynTopo = 1.8 * double(planet.mantleTemp[i]);

        // Intracratonic failed rifts (East African / Dead Sea / Baikal scale) & endorheic collapse basins
        // (Turpan / Qattara / Death Valley scale): carves dramatic dry sub-sea-level grabens & basins right
        // inside large continents without altering finite felsic/basalt mass conservation!
        double cratonBasin = 0.0;
        const double contInterior = std::clamp((hf - 10500.0) / 8500.0, 0.0, 1.0) * (1.0 - oceanShare);
        if (contInterior > 0.02) {
            const Vec3 u = grid.centre[i];
            Vec3 ur = u;
            rotateNoise3(ur.x, ur.y, ur.z);
            // Warp rift trace organically across the continent.
            const double wx = gradientNoise3(planet.seed ^ 0x6a11ULL, u.x * 3.4, u.y * 3.4, u.z * 3.4);
            const double wy = gradientNoise3(planet.seed ^ 0x6a22ULL, ur.x * 3.4 + 2.1, ur.y * 3.4 - 1.3, ur.z * 3.4 + 0.9);
            const double wz = gradientNoise3(planet.seed ^ 0x6a33ULL, u.x * 3.4 - 1.7, u.y * 3.4 + 2.5, u.z * 3.4 - 1.1);
            const Vec3 uw = normalized(u + Vec3{wx, wy, wz} * 0.085);

            // A. Continental rift graben trough (~150-240 km wide) with raised +240 m rift-shoulder flanks.
            const double riftProv = std::clamp((gradientNoise3(planet.seed ^ 0x6b01ULL, u.x * 2.4, u.y * 2.4, u.z * 2.4) + 0.12) / 0.58, 0.0, 1.0);
            const double rVal = std::abs(gradientNoise3(planet.seed ^ 0x6b11ULL, uw.x * 7.2, uw.y * 7.2, uw.z * 7.2));
            const double trough = std::clamp((0.15 - rVal) / 0.15, 0.0, 1.0);
            const double troughS = trough * trough * (3.0 - 2.0 * trough);
            const double shoulder = std::exp(-std::pow((rVal - 0.21) / 0.085, 2.0));
            cratonBasin += (240.0 * shoulder - 1150.0 * troughS) * riftProv * contInterior;

            // B. Closed endorheic tectonic depression basins (~160-280 km across, dropping -600..-1050 m).
            const double bNoise = gradientNoise3(planet.seed ^ 0x6c11ULL, ur.x * 8.6, ur.y * 8.6, ur.z * 8.6);
            if (bNoise > 0.24) {
                const double bq = std::clamp((bNoise - 0.24) / 0.44, 0.0, 1.0);
                const double bSmooth = bq * bq * (3.0 - 2.0 * bq);
                cratonBasin -= 1020.0 * bSmooth * contInterior;
            }
        }

        planet.elevation[i] = float(ReferenceDatum + buoyF + buoyB + buoyS - subsidence - trench - riftFlex + dynTopo + cratonBasin);
    }

    // Precompute smooth area-weighted per-vertex tangent elevation gradients so continuous SphereQuery
    // never suffers C⁰ slope discontinuities across 111 km icosahedral triangle edges.
    planet.macroGrad.assign(size_t(n), Vec3{});
    std::vector<double> wSum(size_t(n), 0.0);
    for (const IcoTriangle& t : grid.triangles) {
        const size_t i0 = size_t(t.v[0]), i1 = size_t(t.v[1]), i2 = size_t(t.v[2]);
        const Vec3 p0 = grid.centre[i0], p1 = grid.centre[i1], p2 = grid.centre[i2];
        const Vec3 e0 = p1 - p0, e1 = p2 - p0;
        const Vec3 cr = cross(e0, e1);
        const double area2 = dot(cr, cr);
        if (area2 < 1e-18) continue;
        const double area = std::sqrt(area2);
        const double h0 = double(planet.elevation[i0]);
        const double dh1 = double(planet.elevation[i1]) - h0;
        const double dh2 = double(planet.elevation[i2]) - h0;
        const Vec3 g = (cross(e1, cr) * dh1 + cross(cr, e0) * dh2) * (1.0 / (area2 * PlanetRadius));
        planet.macroGrad[i0] = planet.macroGrad[i0] + g * area; wSum[i0] += area;
        planet.macroGrad[i1] = planet.macroGrad[i1] + g * area; wSum[i1] += area;
        planet.macroGrad[i2] = planet.macroGrad[i2] + g * area; wSum[i2] += area;
    }
    for (int32_t c = 0; c < n; ++c) {
        const size_t i = size_t(c);
        if (wSum[i] > 0.0) {
            const Vec3 u = grid.centre[i];
            const Vec3 g = planet.macroGrad[i] * (1.0 / wSum[i]);
            planet.macroGrad[i] = g - u * dot(g, u);
        }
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
    std::vector<float> filledH(size_t(n), 0.0f);
    std::vector<int32_t> order;
    order.reserve(size_t(n));

    for (int32_t c = 0; c < n; ++c) {
        const bool isSea = planet.oceanMask.empty()
            ? (planet.elevation[size_t(c)] <= sea)
            : (planet.elevation[size_t(c)] <= sea && planet.oceanMask[size_t(c)] > 0.5f);
        if (isSea) {
            visited[size_t(c)] = 1;
            filledH[size_t(c)] = planet.elevation[size_t(c)];
            pq.push({planet.elevation[size_t(c)], c});
        }
    }
    if (pq.empty()) return;

    while (!pq.empty()) {
        const auto [h, cur] = pq.top();
        pq.pop();
        filledH[size_t(cur)] = h;
        order.push_back(cur);
        const uint8_t deg = grid.degree[size_t(cur)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t nb = grid.neighbors[size_t(cur)][k];
            if (visited[size_t(nb)]) continue;
            visited[size_t(nb)] = 1;
            downstream[size_t(nb)] = cur;
            // Tiny seeded hash jitter breaks flat-plain ties organically instead of aligning to IcoGrid index order.
            const float jitter = float(unit(hash(planet.seed ^ 0x50464c44ULL, uint64_t(nb)))) * 1e-3f;
            pq.push({std::max(h, planet.elevation[size_t(nb)] + jitter), nb});
        }
    }

    // 2. Accumulate river discharge Q (m³/yr) upstream -> downstream and persist freshwater lakes/rivers (DREV-014).
    std::vector<double> discharge(size_t(n), 0.0);
    for (int32_t c = 0; c < n; ++c) {
        const size_t i = size_t(c);
        if (planet.elevation[i] <= sea) continue;
        const double rain = planet.precipitation[i] > 0.01f
            ? double(planet.precipitation[i])
            : (0.35 + 1.4 * std::pow(std::sqrt(std::max(0.0, 1.0 - grid.centre[i].z * grid.centre[i].z)), 3.0));
        discharge[i] = rain * grid.area[i];
    }
    for (int idx = int(order.size()) - 1; idx >= 0; --idx) {
        const int32_t c = order[size_t(idx)];
        const int32_t dn = downstream[size_t(c)];
        if (dn >= 0 && planet.elevation[size_t(c)] > sea) discharge[size_t(dn)] += discharge[size_t(c)];
    }

    planet.riverDischarge.assign(size_t(n), 0.0f);
    planet.freshwaterLevel.assign(size_t(n), -1e5f);
    planet.seaOverflowMask.assign(size_t(n), 0);
    planet.seaOverflowPrev.assign(size_t(n), -1e5f);
    for (int32_t c = 0; c < n; ++c) {
        const size_t i = size_t(c);
        planet.riverDischarge[i] = float(discharge[i]);
        const bool isOcean = !planet.oceanWet.empty() ? (planet.oceanWet[i] != 0) : (planet.elevation[i] <= sea);
        if (isOcean) continue;
        const double elev = double(planet.elevation[i]);
        const double lakeSpill = double(filledH[i]);
        const double prec = double(planet.precipitation[i]);
        if (lakeSpill > elev + 0.5 && prec > 0.22) {
            planet.freshwaterLevel[i] = float(lakeSpill);
        } else if (discharge[i] > 5e9 && prec > 0.15) {
            const double stage = std::clamp(0.4 + 1.8 * std::pow(discharge[i] / 1e11, 0.35), 0.4, 8.0);
            planet.freshwaterLevel[i] = float(elev + stage);
        }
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

    // Physical 3-cell atmospheric wind direction on S² (trade easterlies <23°, westerlies 23-67°,
    // true polar easterlies >67°, with meridional convergence vanishing smoothly at both poles).
    const auto prevailingWind = [](Vec3 u) -> Vec3 {
        const double lat = std::asin(std::clamp(u.z, -1.0, 1.0));
        const double cosLat = std::cos(lat);
        const SurfaceFrame f = geographicFrame(u);   // f.first = east, f.second = north
        const double zonal = -std::cos(lat * 4.0);
        const double merid = -0.32 * std::sin(lat * 6.0) * cosLat;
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
        // and orographic mountain rain shadows (stops rain-shadow accumulation once fetch reaches open ocean!).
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
                const TriangleSample tri = locateTriangle(grid, pos, hint);
                hint = tri.v[0];
                const double hRel = sampleField(planet.elevation, tri) - planet.seaLevel;
                const double wt = std::exp(-double(step) * 0.22);
                wTotal += wt;
                if (hRel <= 0.0) {
                    oceanFetch += wt;
                    hitOcean = true;
                } else if (!hitOcean) {
                    landDistKm += 240.0;
                    maxUpwindAlt = std::max(maxUpwindAlt, hRel);
                }
            }
            if (wTotal > 0.0) oceanFetch /= wTotal;
        }

        // Planetary ocean-gyre / stationary-Rossby thermal wave (±6.5 K) + stronger maritime western-boundary
        // moderation so polar snowlines & climate zones undulate naturally instead of forming straight latitude circles.
        const double thermalWave = hasOcean
            ? 6.5 * fractalNoise3(planet.seed ^ 0x54484552ULL, u.x * 2.1, u.y * 2.1, u.z * 2.1, 2, 0.45)
            : 0.0;
        const double maritimeShift = hasOcean ? (oceanFetch - 0.45) * (9.5 * absSin - 2.5) : 0.0;
        // Real Earth surface air temperature + physical -6.5 K/km atmospheric lapse rate!
        planet.temperature[i] = float(baseHeat + 51.0 * cosLat + maritimeShift + thermalWave - 0.0065 * alt + lavaBoost);

        if (hasOcean) {
            // Moist windward coasts & islands stay lush green; leeward rain shadows & continental interiors dry out.
            // Strong rotated 2-octave jet-stream/Hadley warp (±0.145 in sin(lat)) eliminates horizontal desert stripes!
            const double latWarp = 0.145 * fractalNoise3(planet.seed ^ 0x434c494dULL, u.x * 2.6, u.y * 2.6, u.z * 2.6, 2, 0.48);
            const double effAbsSin = std::clamp(absSin + latWarp, 0.0, 1.0);
            const double itcz = 1.45 * std::exp(-std::pow(effAbsSin / 0.23, 2.0));
            const double stormTrack = 0.72 * std::exp(-std::pow((effAbsSin - 0.74) / 0.21, 2.0));
            const double subtropSubside = std::exp(-std::pow((effAbsSin - 0.43) / 0.17, 2.0));
            const double continentality = std::exp(-landDistKm / 1850.0);
            const double rainShadow = std::exp(-std::max(0.0, maxUpwindAlt - 850.0) / 1250.0);
            const double moistureSupply = (0.28 + 0.86 * oceanFetch * (0.45 + 0.55 * continentality)) * rainShadow;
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

    // Smooth precipitation over IcoGrid neighbors (2 light diffusive passes) to remove discrete upwind-step
    // hex checkerboarding while preserving sharp orographic rain shadows & coastal gradients.
    if (hasOcean) {
        std::vector<float> tmp(size_t(grid.cells));
        for (int pass = 0; pass < 2; ++pass) {
            for (int32_t c = 0; c < grid.cells; ++c) {
                const uint8_t deg = grid.degree[size_t(c)];
                double sum = 0.0;
                for (uint8_t k = 0; k < deg; ++k) sum += double(planet.precipitation[size_t(grid.neighbors[size_t(c)][k])]);
                tmp[size_t(c)] = float(0.58 * double(planet.precipitation[size_t(c)]) + 0.42 * (sum / double(deg)));
            }
            planet.precipitation.swap(tmp);
        }
    }
}

void solveSphereSeaLevel(SpherePlanet& planet) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    // Restore any pre-existing freshwaterLevel that a previous sill-overflow solve raised (never wiping
    // pre-existing fluvial lakes, and never leaking stale sea overflow; DREV-015).
    if (planet.seaOverflowMask.size() == n && planet.freshwaterLevel.size() == n) {
        const bool hasPrev = planet.seaOverflowPrev.size() == n;
        for (size_t i = 0; i < n; ++i) {
            if (planet.seaOverflowMask[i]) {
                planet.freshwaterLevel[i] = hasPrev ? planet.seaOverflowPrev[i] : -1e5f;
            }
        }
    }
    planet.seaOverflowMask.assign(n, 0);
    planet.seaOverflowPrev.assign(n, -1e5f);
    if (planet.surfaceWater <= 0.0 || n == 0) {
        planet.seaLevel = -1e5;
        planet.oceanWet.assign(n, 0);
        planet.oceanMask.assign(n, 0.0f);
        planet.tideMoments = {};
        return;
    }

    // Effective available storage floor per cell (dry bed OR preexisting fluvial lake surface). Using one
    // consistent `baseFloor` across both the outer sea-level solver and sub-sill `spillIntoGroup` guarantees
    // exact liquid volume conservation: if preexisting lakes leave less room below `curSpill` than
    // `overflowExcess`, the breached basin naturally merges into the ocean and raises `seaLevel` above `curSpill`
    // rather than dropping remainder water (DREV-015).
    std::vector<double> baseFloor(n, 0.0);
    const bool hasFresh = planet.freshwaterLevel.size() == n;
    for (size_t i = 0; i < n; ++i) {
        baseFloor[i] = hasFresh
            ? std::max(double(planet.elevation[i]), double(planet.freshwaterLevel[i]))
            : double(planet.elevation[i]);
    }

    // Coupled Priority-Flood (Barnes et al. 2014) sea-level solver: orders all cells by monotone spill elevation
    // from oceanic-crust seeds (hf < 9 km, or deepest cell if none) so flooded area, sea level, and water volume
    // are solved jointly across any sill overflow without uncoupled post-solve flooding (DREV-015).
    using HeapNode = std::pair<double, int32_t>;
    std::priority_queue<HeapNode, std::vector<HeapNode>, std::greater<HeapNode>> pq;
    std::vector<uint8_t> queued(n, 0);
    std::vector<uint8_t> isSeed(n, 0);
    int32_t deepestCell = 0;
    for (size_t i = 0; i < n; ++i) {
        if (baseFloor[i] < baseFloor[size_t(deepestCell)]) deepestCell = int32_t(i);
        const double hf = planet.felsic[i] / grid.area[i];
        if (hf < 9000.0) {
            queued[i] = 1;
            isSeed[i] = 1;
            pq.push({baseFloor[i], int32_t(i)});
        }
    }
    if (pq.empty()) {
        queued[size_t(deepestCell)] = 1;
        isSeed[size_t(deepestCell)] = 1;
        pq.push({baseFloor[size_t(deepestCell)], deepestCell});
    }

    std::vector<HeapNode> spillOrder;
    spillOrder.reserve(n);
    while (!pq.empty()) {
        const auto [spillH, cur] = pq.top();
        pq.pop();
        spillOrder.push_back({spillH, cur});
        const uint8_t deg = grid.degree[size_t(cur)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int32_t nb = grid.neighbors[size_t(cur)][k];
            if (queued[size_t(nb)]) continue;
            queued[size_t(nb)] = 1;
            pq.push({std::max(spillH, baseFloor[size_t(nb)]), nb});
        }
    }

    double areaBelow = 0.0, weighted = 0.0;
    double level = spillOrder[0].first;
    size_t wetEnd = spillOrder.size();
    bool spillOverflow = false;
    double overflowExcess = 0.0;
    size_t overflowStart = 0;
    size_t overflowEnd = 0;
    for (size_t i = 0; i < spillOrder.size();) {
        const double curSpill = spillOrder[i].first;
        const double prevArea = areaBelow;
        const double prevWeighted = weighted;
        size_t gEnd = i;
        while (gEnd < spillOrder.size() && spillOrder[gEnd].first <= curSpill + 1e-9) {
            const int32_t c = spillOrder[gEnd].second;
            const double a = grid.area[size_t(c)];
            areaBelow += a;
            weighted += a * baseFloor[size_t(c)];
            ++gEnd;
        }
        const double nextSpill = gEnd < spillOrder.size() ? spillOrder[gEnd].first : 1e30;
        if (areaBelow * nextSpill - weighted >= planet.surfaceWater) {
            const double solved = (planet.surfaceWater + weighted) / areaBelow;
            if (solved >= curSpill) {
                level = solved;
                wetEnd = gEnd;
            } else {
                // Sill jump discontinuity (DREV-015): connected ocean fills right to the sill crest `curSpill`
                // keeping `oceanWet` strictly graph-connected across [0, i), while spilled excess water fills
                // the breached sub-sill depression in [i, gEnd) as a separate inland basin (`freshwaterLevel`).
                level = curSpill;
                wetEnd = i;
                spillOverflow = true;
                overflowExcess = std::max(0.0, planet.surfaceWater - (prevArea * curSpill - prevWeighted));
                overflowStart = i;
                overflowEnd = gEnd;
            }
            break;
        }
        i = gEnd;
    }
    planet.seaLevel = level;

    // Exact connected wet ocean mask (NO shoreline dilation) + its degree-1/2/3 tide moments (DREV-015/041).
    planet.oceanWet.assign(n, 0);
    WetTideMoments moments{};
    moments.radius = PlanetRadius + planet.seaLevel;
    for (size_t k = 0; k < wetEnd; ++k) {
        const size_t c = size_t(spillOrder[k].second);
        if (baseFloor[c] > level + 1e-9) continue;
        planet.oceanWet[c] = 1;
        const double a = grid.area[c];
        const Vec3 u = grid.centre[c];
        const double uv[3]{u.x, u.y, u.z};
        moments.wetArea += a;
        for (int p = 0; p < 3; ++p) {
            moments.m1[p] += a * uv[p];
            for (int q = 0; q < 3; ++q) {
                const double au = a * uv[p] * uv[q];
                moments.m2[p][q] += au;
                for (int r = 0; r < 3; ++r) {
                    moments.m3[p][q][r] += au * uv[r];
                }
            }
        }
    }
    if (spillOverflow && overflowExcess > 0.0) {
        // Fill breached sub-sill depressions via scoped recursive Priority-Flood starting from the breached ocean
        // frontier. Accounts for preexisting fluvial lake levels (`baseFloor = max(elev, preexistingLake)`) so
        // overflow adds its full physical volume on top of preexisting lakes and passes over already-full lakes,
        // and drains each simultaneous equal-height sill wave together for neighbor-order invariance (DREV-015).
        if (planet.freshwaterLevel.size() != n) planet.freshwaterLevel.assign(n, -1e5f);
        std::vector<uint8_t> inGroup(n, 0);
        for (size_t k = overflowStart; k < overflowEnd; ++k) inGroup[size_t(spillOrder[k].second)] = 1;

        auto writeOverflow = [&](int32_t c, double targetLevel) {
            const size_t ci = size_t(c);
            if (baseFloor[ci] >= targetLevel - 1e-9) return;
            if (float(targetLevel) > planet.freshwaterLevel[ci]) {
                if (!planet.seaOverflowMask[ci]) {
                    planet.seaOverflowPrev[ci] = planet.freshwaterLevel[ci];
                    planet.seaOverflowMask[ci] = 1;
                }
                planet.freshwaterLevel[ci] = float(targetLevel);
            }
        };

        // Scoped recursive Priority-Flood: each recursion level owns its own `sillQueue` & `sillVisited`
        // at `capLevel` so secondary lower sills (`curH < level`) never leak into the outer queue and
        // multi-branch Y-forks conserve 100% of overflow volume symmetrically regardless of neighbor order (DREV-015).
        std::vector<uint8_t> filled(n, 0);
        auto spillIntoGroup = [&](auto&& self, double vol, double capLevel,
                                  const std::vector<uint8_t>& groupMask,
                                  std::vector<int32_t> sillQueue) -> double {
            std::vector<uint8_t> sillVisited(n, 0);
            for (int32_t s : sillQueue) sillVisited[size_t(s)] = 1;
            double rem = vol;
            size_t sillHead = 0;

            while (rem > 1e-9 && sillHead < sillQueue.size()) {
                // Drain the ENTIRE connected frontier of `capLevel` sills (and already-full preexisting lakes at
                // `baseFloor >= capLevel`) simultaneously so symmetric sibling branches fill evenly (DREV-015).
                std::vector<int32_t> basinSeeds;
                std::vector<uint8_t> seedSeen(n, 0);
                while (sillHead < sillQueue.size()) {
                    const int32_t sc = sillQueue[sillHead++];
                    if (baseFloor[size_t(sc)] < capLevel - 1e-9) {
                        if (!filled[size_t(sc)] && !seedSeen[size_t(sc)]) {
                            seedSeen[size_t(sc)] = 1;
                            basinSeeds.push_back(sc);
                        }
                        continue;
                    }
                    const uint8_t deg = grid.degree[size_t(sc)];
                    for (uint8_t d = 0; d < deg; ++d) {
                        const int32_t nb = grid.neighbors[size_t(sc)][d];
                        if (!groupMask[size_t(nb)]) continue;
                        if (baseFloor[size_t(nb)] < capLevel - 1e-9) {
                            if (!filled[size_t(nb)] && !seedSeen[size_t(nb)]) {
                                seedSeen[size_t(nb)] = 1;
                                basinSeeds.push_back(nb);
                            }
                        } else if (!sillVisited[size_t(nb)] && baseFloor[size_t(nb)] <= capLevel + 1e-9) {
                            sillVisited[size_t(nb)] = 1;
                            sillQueue.push_back(nb);
                        }
                    }
                }
                if (basinSeeds.empty()) break;

                std::priority_queue<HeapNode, std::vector<HeapNode>, std::greater<HeapNode>> lpq;
                std::vector<uint8_t> lQueued(n, 0);
                for (int32_t s : basinSeeds) {
                    if (filled[size_t(s)] || lQueued[size_t(s)]) continue;
                    lQueued[size_t(s)] = 1;
                    lpq.push({baseFloor[size_t(s)], s});
                }
                if (lpq.empty()) continue;

                std::vector<HeapNode> localOrder;
                while (!lpq.empty()) {
                    const auto [lh, cur] = lpq.top();
                    lpq.pop();
                    if (lh >= capLevel - 1e-9) break;
                    localOrder.push_back({lh, cur});
                    const uint8_t deg = grid.degree[size_t(cur)];
                    for (uint8_t d = 0; d < deg; ++d) {
                        const int32_t nb = grid.neighbors[size_t(cur)][d];
                        if (!groupMask[size_t(nb)] || filled[size_t(nb)] || lQueued[size_t(nb)]) continue;
                        const double nSpill = std::max(lh, baseFloor[size_t(nb)]);
                        if (nSpill >= capLevel - 1e-9) continue;
                        lQueued[size_t(nb)] = 1;
                        lpq.push({nSpill, nb});
                    }
                }
                if (localOrder.empty()) continue;

                double lArea = 0.0, lWeighted = 0.0;
                bool settled = false;
                for (size_t i = 0; i < localOrder.size();) {
                    const double curH = localOrder[i].first;
                    const double prevArea = lArea;
                    const double prevWeighted = lWeighted;
                    size_t gEnd = i;
                    while (gEnd < localOrder.size() && localOrder[gEnd].first <= curH + 1e-9) {
                        const size_t c = size_t(localOrder[gEnd].second);
                        lArea += grid.area[c];
                        lWeighted += grid.area[c] * baseFloor[c];
                        ++gEnd;
                    }
                    const double nextH = gEnd < localOrder.size() ? localOrder[gEnd].first : capLevel;
                    if (lArea * nextH - lWeighted >= rem) {
                        const double solved = (rem + lWeighted) / lArea;
                        if (solved >= curH - 1e-9) {
                            for (size_t k = 0; k < gEnd; ++k) {
                                const int32_t c = localOrder[k].second;
                                writeOverflow(c, solved);
                                filled[size_t(c)] = 1;
                            }
                            rem = 0.0;
                        } else {
                            // Secondary sill jump at `curH` (< capLevel): fill [0, i) to `curH`, then spill
                            // remaining volume into a scoped `subGroup` seeded with ALL adjacent `curH` sills.
                            for (size_t k = 0; k < i; ++k) {
                                const int32_t c = localOrder[k].second;
                                writeOverflow(c, curH);
                                filled[size_t(c)] = 1;
                            }
                            const double subRem = std::max(0.0, rem - (prevArea * curH - prevWeighted));
                            std::vector<uint8_t> subGroup(n, 0);
                            for (size_t k = i; k < gEnd; ++k) subGroup[size_t(localOrder[k].second)] = 1;
                            std::vector<uint8_t> subQueued(n, 0);
                            std::vector<int32_t> subSills;
                            for (size_t k = 0; k < i; ++k) {
                                const int32_t fc = localOrder[k].second;
                                const uint8_t deg = grid.degree[size_t(fc)];
                                for (uint8_t d = 0; d < deg; ++d) {
                                    const int32_t nb = grid.neighbors[size_t(fc)][d];
                                    if (subGroup[size_t(nb)] && !subQueued[size_t(nb)]
                                        && baseFloor[size_t(nb)] <= curH + 1e-9) {
                                        subQueued[size_t(nb)] = 1;
                                        subSills.push_back(nb);
                                    }
                                }
                            }
                            for (int32_t bs : basinSeeds) {
                                if (subGroup[size_t(bs)] && !subQueued[size_t(bs)]
                                    && baseFloor[size_t(bs)] <= curH + 1e-9) {
                                    subQueued[size_t(bs)] = 1;
                                    subSills.push_back(bs);
                                }
                            }
                            rem = self(self, subRem, curH, subGroup, std::move(subSills));
                        }
                        settled = true;
                        break;
                    }
                    i = gEnd;
                }
                if (!settled) {
                    const double used = std::max(0.0, lArea * capLevel - lWeighted);
                    for (const auto& [_, c] : localOrder) {
                        writeOverflow(c, capLevel);
                        filled[size_t(c)] = 1;
                        const uint8_t deg = grid.degree[size_t(c)];
                        for (uint8_t d = 0; d < deg; ++d) {
                            const int32_t nb = grid.neighbors[size_t(c)][d];
                            if (groupMask[size_t(nb)] && !sillVisited[size_t(nb)]
                                && baseFloor[size_t(nb)] >= capLevel - 1e-9
                                && baseFloor[size_t(nb)] <= capLevel + 1e-9) {
                                sillVisited[size_t(nb)] = 1;
                                sillQueue.push_back(nb);
                            }
                        }
                    }
                    rem = std::max(0.0, rem - used);
                }
            }
            return rem;
        };

        std::vector<uint8_t> initQueued(n, 0);
        std::vector<int32_t> initSills;
        for (size_t k = 0; k < wetEnd; ++k) {
            const int32_t oc = spillOrder[k].second;
            const uint8_t deg = grid.degree[size_t(oc)];
            for (uint8_t d = 0; d < deg; ++d) {
                const int32_t nb = grid.neighbors[size_t(oc)][d];
                if (inGroup[size_t(nb)] && !initQueued[size_t(nb)] && baseFloor[size_t(nb)] <= level + 1e-9) {
                    initQueued[size_t(nb)] = 1;
                    initSills.push_back(nb);
                }
            }
        }
        // Also seed any initial Priority-Flood ocean seed that landed inside [overflowStart, overflowEnd)
        // (covers `wetEnd == 0` or disconnected oceanic seeds breaching into sub-sill basins; DREV-015).
        for (size_t k = overflowStart; k < overflowEnd; ++k) {
            const int32_t c = spillOrder[k].second;
            if (isSeed[size_t(c)] && !initQueued[size_t(c)] && baseFloor[size_t(c)] <= level + 1e-9) {
                initQueued[size_t(c)] = 1;
                initSills.push_back(c);
            }
        }
        (void)spillIntoGroup(spillIntoGroup, overflowExcess, level, inGroup, std::move(initSills));
    }
    if (moments.wetArea > 0.0) {
        const double invA = 1.0 / moments.wetArea;
        for (int p = 0; p < 3; ++p) {
            moments.m1[p] *= invA;
            for (int q = 0; q < 3; ++q) {
                moments.m2[p][q] *= invA;
                for (int r = 0; r < 3; ++r) {
                    moments.m3[p][q][r] *= invA;
                }
            }
        }
    }
    planet.tideMoments = moments;

    // Dilate visual oceanMask by 1 ring onto immediate shoreline cells touching open ocean so coastal coves, beaches &
    // fjords flood naturally, while atmosphere evaporation & tide volume conservation strictly read `oceanWet`!
    planet.oceanMask.assign(n, 0.0f);
    for (size_t i = 0; i < n; ++i) {
        if (planet.oceanWet[i]) {
            planet.oceanMask[i] = 1.0f;
            continue;
        }
        const uint8_t deg = grid.degree[i];
        for (uint8_t k = 0; k < deg; ++k) {
            if (planet.oceanWet[size_t(grid.neighbors[i][k])]) {
                planet.oceanMask[i] = 1.0f;
                break;
            }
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
