#include "water/fn/WaterFlow.hpp"
#include "core/fn/Exact.hpp"

#include "geometry/fn/Frame.hpp"
#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::water {

WaveForcing computeWaveForcing(
    const planet::Planet& planet,
    const geometry::TangentAnchor& anchor,
    double eyeX,
    double eyeZ,
    double windX,
    double windZ,
    double seaLevel,
    double tideHeight,
    double localCurrentX,
    double localCurrentZ,
    double localBedDepth) {
    WaveForcing f{};
    f.currentX = localCurrentX;
    f.currentZ = localCurrentZ;
    f.localBedDepth = std::max(0.25, localBedDepth);
    f.fetchMeters = 0.0;
    f.swellHeight = 0.0;
    if (planet.ocean.surfaceWater <= 0.0 || seaLevel < -50000.0) return f;

    const double sea = seaLevel + tideHeight;
    int32_t hint = -1;
    const auto openAt = [&](double dx, double dz, double footprint) {
        const geometry::Vec3 direction = normalized(anchor.up * anchor.radius
            + anchor.east * (eyeX + dx) + anchor.south * (eyeZ + dz));
        const auto column = terrain::sampleTerrain(planet, direction, &hint, footprint);
        return column.oceanConnected && column.ground < sea - 0.15;
    };
    if (!openAt(0.0, 0.0, 0.0)) return f;

    // Prescribed fair-weather incoming swell (Ardhuin et al. 2009, credits/coasts.md).
    // Exposure to basin-scale water gates the boundary. Geographic directions carry
    // a broad eastward bias and stay coherent through changes of local wind or anchor.
    const geometry::Vec3 u = normalized(geometry::localToEcef(anchor, eyeX, 0.0, eyeZ));
    const geometry::SurfaceFrame geographic = geometry::geographicFrame(u);
    constexpr std::array<double, 6> distances{512.0, 2000.0, 8000.0, 32000.0, 128000.0, 256000.0};
    constexpr double shelterProbe = 256.0;
    constexpr double shelfStep = 8.0;
    geometry::Vec3 incoming{};
    double energy = 0.0, total = 0.0;
    for (int i = 0; i < 8; ++i) {
        const double angle = double(i) * 0.7853981633974483;
        double sine, cosine;
        core::exact::sincos(angle, sine, cosine);
        const geometry::Vec3 direction = geographic.first * cosine + geographic.second * sine;
        const double x = dot(direction, anchor.east), z = dot(direction, anchor.south);
        const double weight = 1.0 + 0.62 * core::exact::cos(angle - 0.38);
        total += weight;
        double reach = 0.0;
        for (double near = shelfStep; near <= shelterProbe; near += shelfStep) {
            if (!openAt(-x * near, -z * near, shelfStep * 0.25)) break;
            reach = near;
        }
        if (reach < shelterProbe) continue;
        for (const double distance : distances) {
            const bool open = openAt(-x * distance, -z * distance, std::min(distance * 0.10, 2000.0));
            if (!open) {
                // A fractional reach keeps the change between exposure bands continuous.
                double lo = reach, hi = distance;
                for (int j = 0; j < 6; ++j) {
                    const double mid = 0.5 * (lo + hi);
                    if (openAt(-x * mid, -z * mid, std::min(mid * 0.10, 2000.0))) lo = mid;
                    else hi = mid;
                }
                reach = lo;
                break;
            }
            reach = distance;
        }
        const double exposure = std::clamp((reach - 2000.0) / 126000.0, 0.0, 1.0);
        const double share = weight * exposure * exposure;
        energy += share;
        incoming = incoming + direction * share;
    }
    if (energy > 0.0) {
        const double exposure = std::sqrt(energy / total);
        const double resultant = length(incoming);
        // A single incoming direction cannot represent equally opposed sectors.
        // Fade that coherent carrier through cancellation before its heading reverses.
        const double coherence = std::clamp((resultant / energy - 0.06) / 0.14, 0.0, 1.0);
        // Ardhuin et al. (2009) open-ocean fair-weather swell median (~1.8–2.1 m, 8–11 s period).
        f.swellHeight = 2.05 * exposure * coherence * coherence * (3.0 - 2.0 * coherence);
        f.swellPeriod = 8.2 + 2.4 * exposure;
        const geometry::Vec3 axis = resultant > 1e-8 ? incoming * (1.0 / resultant) : geographic.first;
        f.swellDirX = dot(axis, anchor.east);
        f.swellDirZ = dot(axis, anchor.south);
    }

    const double speed = core::exact::hypot(windX, windZ);
    if (speed <= 0.15) return f;
    const auto upwind = [&](double distance, double footprint) {
        return openAt(-distance * windX / speed, -distance * windZ / speed, footprint);
    };

    // Protect near barriers at 8 m and progressively coarsen offshore; the resolution is finite.
    struct Segment { double end, step; };
    constexpr std::array<Segment, 5> segments{{
        {512.0, 8.0}, {4096.0, 32.0}, {32768.0, 256.0}, {131072.0, 1024.0}, {420000.0, 2048.0},
    }};
    for (const auto [end, step] : segments) {
        while (f.fetchMeters < end) {
            const double distance = std::min(end, f.fetchMeters + step);
            if (upwind(distance, step * 0.25)) {
                f.fetchMeters = distance;
                continue;
            }
            double low = f.fetchMeters, high = distance;
            for (int split = 0; split < 6; ++split) {
                const double middle = 0.5 * (low + high);
                if (upwind(middle, 0.0)) low = middle;
                else high = middle;
            }
            f.fetchMeters = low;
            return f;
        }
    }
    return f;
}

WaveForcing computeWaveForcing(
    const sim::SphereWorld& world,
    const geometry::TangentAnchor& anchor,
    double eyeX,
    double eyeZ,
    double windX,
    double windZ,
    double seaLevel,
    double tideHeight,
    double localCurrentX,
    double localCurrentZ,
    double localBedDepth) {
    return computeWaveForcing(
        world.planet, anchor, eyeX, eyeZ, windX, windZ, seaLevel, tideHeight,
        localCurrentX, localCurrentZ, localBedDepth);
}

} // namespace derivean::water
