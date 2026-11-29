#include "water/fn/WaterFlow.hpp"
#include "core/fn/Exact.hpp"

#include "sphere/fn/SphereQuery.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::sim {

WaveForcing computeWaveForcing(
    const SpherePlanet& planet,
    const TangentAnchor& anchor,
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
    // Distant wind is not an incoming wave boundary condition. No swell is sourced without a travel history.
    f.swellHeight = 0.0;

    const double speed = exact::hypot(windX, windZ);
    if (planet.surfaceWater <= 0.0 || seaLevel < -50000.0 || speed <= 0.15) return f;
    f.swellDirX = windX / speed;
    f.swellDirZ = windZ / speed;
    const double sea = seaLevel + tideHeight;
    int32_t hint = -1;
    const auto openAt = [&](double distance, double footprint) {
        const double x = eyeX - f.swellDirX * distance;
        const double z = eyeZ - f.swellDirZ * distance;
        const Vec3 dir = normalized(anchor.up * anchor.radius + anchor.east * x + anchor.south * z);
        const auto column = sampleSphereTerrain(planet, dir, &hint, footprint);
        return column.oceanConnected && column.ground < sea - 0.15;
    };

    // Protect near barriers at 8 m and progressively coarsen offshore; the resolution is finite.
    struct Segment { double end, step; };
    constexpr std::array<Segment, 5> segments{{
        {512.0, 8.0}, {4096.0, 32.0}, {32768.0, 256.0}, {131072.0, 1024.0}, {420000.0, 2048.0},
    }};
    if (!openAt(0.0, 0.0)) return f;
    for (const auto [end, step] : segments) {
        while (f.fetchMeters < end) {
            const double distance = std::min(end, f.fetchMeters + step);
            if (openAt(distance, step * 0.25)) {
                f.fetchMeters = distance;
                continue;
            }
            double low = f.fetchMeters, high = distance;
            for (int split = 0; split < 6; ++split) {
                const double middle = 0.5 * (low + high);
                if (openAt(middle, 0.0)) low = middle;
                else high = middle;
            }
            f.fetchMeters = low;
            return f;
        }
    }
    return f;
}

WaveForcing computeWaveForcing(
    const SphereWorld& world,
    const TangentAnchor& anchor,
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

} // namespace derivean::sim
