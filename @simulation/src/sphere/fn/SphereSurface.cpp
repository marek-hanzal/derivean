#include "sphere/fn/SphereSurface.hpp"

#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SpherePlanet.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::sim {
namespace {

constexpr double BasaltDensity = 2990.0;      // kg/m³
constexpr double FelsicDensity = 2740.0;      // kg/m³
constexpr double SedimentDensity = 2550.0;    // kg/m³
constexpr double ReferenceDatum = -6400.0;    // m baseline reference depth
constexpr double SpreadStart = 40000.0;       // m orogenic gravitational collapse onset (Molnar & Lyon-Caen 1988)
constexpr double SpreadRange = 18000.0;
constexpr double DenudationTime = 22.0 * Myr;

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
        // Parsons-Sclater oceanic thermal subsidence with sqrt(crustAge) up to 180 Myr.
        const double ageMyr = std::clamp(double(planet.crustAge[i]) / Myr, 0.0, 180.0);
        const double subsidence = 2400.0 * std::sqrt(ageMyr / 180.0) * std::clamp(1.0 - hf / 14000.0, 0.0, 1.0);
        // Dynamic topography from cached mantle thermal buoyancy (~1.5 m/K).
        const double dynTopo = 1.5 * double(planet.mantleTemp[i]);

        planet.elevation[i] = float(ReferenceDatum + buoyF + buoyB + buoyS - subsidence + dynTopo);
    }
}

void spreadSphereCrust(SpherePlanet& planet, double dtYears) {
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double rate = std::clamp(dtYears / (25.0 * Myr), 0.0, 1.0);
    std::vector<double> df(n, 0.0);
    for (int pass = 0; pass < 3; ++pass) {
        std::fill(df.begin(), df.end(), 0.0);
        for (const IcoEdge& e : grid.edges) {
            const size_t il = size_t(e.left), ir = size_t(e.right);
            const double fl = planet.felsic[il] / grid.area[il];
            const double fr = planet.felsic[ir] / grid.area[ir];
            const double ex = std::clamp((std::max(fl, fr) - SpreadStart) / SpreadRange, 0.0, 1.0);
            if (ex <= 0.0) continue;
            const double minArea = std::min(grid.area[il], grid.area[ir]);
            const double flux = 0.48 * rate * ex * std::min(e.weight * minArea, 0.25 * minArea) * (fl - fr);
            const double clamped = flux > 0 ? std::min(flux, 0.14 * planet.felsic[il]) : -std::min(-flux, 0.14 * planet.felsic[ir]);
            df[il] -= clamped;
            df[ir] += clamped;
        }
        for (size_t i = 0; i < n; ++i) planet.felsic[i] = std::max(0.0, planet.felsic[i] + df[i]);
    }
}

void erodeSphereSurface(SpherePlanet& planet, double dtYears) {
    if (planet.surfaceWater <= 0.0 || dtYears <= 0.0) return;
    const IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;
    const float sea = float(planet.seaLevel);
    std::vector<double> load(size_t(n), 0.0);

    for (int32_t c = 0; c < n; ++c) {
        const size_t i = size_t(c);
        if (planet.elevation[i] <= sea) continue;
        const double above = double(planet.elevation[i]) - double(sea);
        const double lat = std::abs(grid.centre[i].z);
        const double wet = 0.4 + 0.6 * std::exp(-lat * lat * 2.5);
        const double hAvail = (planet.felsic[i] + planet.sediment[i]) / grid.area[i];
        const double depth = std::min(hAvail * 0.2, above * (1.0 + above / 2600.0) * wet * dtYears / DenudationTime);
        const double vol = depth * grid.area[i];
        const double fromSed = std::min(planet.sediment[i], vol);
        const double fromFels = std::min(planet.felsic[i], vol - fromSed);
        planet.sediment[i] -= fromSed;
        planet.felsic[i] -= fromFels;
        load[i] = fromSed + fromFels;
        planet.ledger.eroded += load[i];
    }

    // Route weathered sediment 2 hops downhill onto continental shelves & ocean basins (strictly conservative).
    for (int hop = 0; hop < 2; ++hop) {
        std::vector<double> nextLoad(size_t(n), 0.0);
        for (int32_t c = 0; c < n; ++c) {
            const size_t i = size_t(c);
            if (load[i] <= 0.0) continue;
            int32_t low = -1;
            float lowH = planet.elevation[i];
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t nb = grid.neighbors[i][k];
                if (planet.elevation[size_t(nb)] < lowH) lowH = planet.elevation[size_t(nb)], low = nb;
            }
            const double settle = (low < 0 || hop == 1 || planet.elevation[i] <= sea) ? load[i] : 0.45 * load[i];
            planet.sediment[i] += settle;
            planet.ledger.deposited += settle;
            if (low >= 0) nextLoad[size_t(low)] += load[i] - settle;
        }
        load.swap(nextLoad);
    }
}

void finalizeSphereClimate(SpherePlanet& planet) {
    const IcoGrid& grid = *planet.grid;
    const double baseHeat = planet.surfaceKelvin > 360.0 ? planet.surfaceKelvin : 252.0;
    for (int32_t c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        const double sinLat = grid.centre[i].z;
        const double cosLat = std::sqrt(std::max(0.0, 1.0 - sinLat * sinLat));
        const double alt = std::max(0.0, double(planet.elevation[i]) - planet.seaLevel);
        const double lavaBoost = double(planet.magmaShare[i]) * 950.0;
        planet.temperature[i] = float(baseHeat + 50.0 * cosLat - 0.0065 * alt + lavaBoost);
        planet.precipitation[i] = planet.surfaceWater > 0.0
            ? float(0.25 + 1.6 * std::pow(cosLat, 3.0) + 0.6 * std::exp(-std::pow((std::abs(sinLat) - 0.72) / 0.16, 2.0)))
            : 0.0f;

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
