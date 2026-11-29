#include "sphere/fn/SphereSurface.hpp"

#include "core/fn/Noise.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/IcoGrid.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {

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
                double oceanShare = 0.0;
                for (size_t k = 0; k < 3; ++k)
                    oceanShare += tri.w[k] * double(planet.oceanWet[size_t(tri.v[k])]);
                if (oceanShare > 0.5 && hRel <= 0.0) {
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

} // namespace derivean::sim
