#include "water/fn/WaterFlowInternal.hpp"

#include "core/fn/Exact.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/fn/Marine.hpp"
#include "water/fn/FreshwaterIce.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::water {
namespace {

// Manning bed stress and a Shields onset (credits/coasts.md). A small,
// bounded optical share represents fine material stirred off loose beds.
double bedSediment(material::Material material, double depth, double speed) {
    double diameter, share;
    switch (material) {
    case material::Material::Silt: diameter = 0.055e-3; share = 0.28; break;
    case material::Material::Soil: diameter = 0.075e-3; share = 0.20; break;
    case material::Material::Sand: diameter = 0.25e-3; share = 0.08; break;
    default: return 0.0;
    }
    const double n = kManningN;
    const double stress = 1000.0 * kGravity * n * n * speed * speed / core::exact::cbrt(std::max(depth, 0.10));
    const double threshold = 0.045 * 1650.0 * kGravity * diameter;
    return share * smoothstepD(2.0 * threshold, 6.0 * threshold, stress)
        * (1.0 - smoothstepD(3.0, 15.0, depth));
}

} // namespace

void solveWaterFlowVelocities(WaterFlowGrid& g, const FlowSolveInputs& in) {
    const int n = g.size;
    // Compute smooth C^1 uphill terrain gradients (Snell refraction normal & Manning slope) + local flow velocities.
    const double inv2Cell = 1.0 / (2.0 * g.cell);
    const bool hasMarineCurrent = in.planet.ocean.surfaceWater > 0.0 && in.planet.grid &&
        in.planet.ocean.oceanCurrent.size() == size_t(in.planet.grid->cells);
    int32_t currentHint = -1;
    for (int z = 0; z < n; ++z) {
        const int zm = std::max(0, z - 1), zp = std::min(n - 1, z + 1);
        for (int x = 0; x < n; ++x) {
            const int xm = std::max(0, x - 1), xp = std::min(n - 1, x + 1);
            const size_t idx = size_t(z) * size_t(n) + size_t(x);
            const double gx = (in.ground[size_t(z) * size_t(n) + size_t(xp)] - in.ground[size_t(z) * size_t(n) + size_t(xm)]) * inv2Cell;
            const double gz = (in.ground[size_t(zp) * size_t(n) + size_t(x)] - in.ground[size_t(zm) * size_t(n) + size_t(x)]) * inv2Cell;
            g.slopeX[idx] = float(gx);
            g.slopeZ[idx] = float(gz);

            const double depth = double(g.bedDepth[idx]);
            const double slopeMag = core::exact::hypot(gx, gz);
            double vx = 0.0, vz = 0.0;
            double plume = 0.0;

            const auto medium = g.medium[idx];
            const bool river = in.owner[idx] == WetOwner::River;
            const bool retainedSea = in.owner[idx] == WetOwner::RetainedSea;
            if (river) {
                const geometry::Vec3 velocity = geometry::ecefVectorToLocal(in.anchor, in.cached.centers[idx].riverVelocity);
                vx = velocity.x;
                vz = velocity.z;
            } else if (medium == WaterMedium::Marine) {
                // Ocean Ekman + tidal shelf current, accelerated by Bernoulli continuity in shallow/constricted channels
                // and projected tangentially along coastlines (no-penetration boundary condition U . n = 0).
                const double dSafe = std::max(0.35, depth);
                const double straitBoost = 1.0 + 2.4 * smoothstepD(28.0, 2.5, dSafe) * smoothstepD(0.015, 0.14, slopeMag);
                const double shallowDrag = smoothstepD(0.05, 2.2, depth);
                vx = (in.ekmanX + in.tideUx * straitBoost) * shallowDrag;
                vz = (in.ekmanZ + in.tideUz * straitBoost) * shallowDrag;

                if (slopeMag > 0.012 && depth < 18.0) {
                    const double nx = gx / slopeMag, nz = gz / slopeMag;
                    const double vn = vx * nx + vz * nz;
                    const double wallShare = smoothstepD(18.0, 1.5, dSafe) * smoothstepD(0.012, 0.08, slopeMag);
                    vx -= nx * vn * wallShare;
                    vz -= nz * vn * wallShare;
                }
            }

            // Legacy inland sheets can infer flow from their head gradient.
            // Resolved river velocities come directly from the channel solve.
            const double qM3s = in.discharge[idx] / 31557600.0;
            if (!river && qM3s > 0.05 && medium == WaterMedium::Fresh) {
                const FlowCell here{x, z};
                const auto slope = [&](Face minus, Face plus, size_t stride) {
                    const bool readMinus = allows(g, here, minus) && in.owner[idx - stride] != WetOwner::River;
                    const bool readPlus = allows(g, here, plus) && in.owner[idx + stride] != WetOwner::River;
                    if (readMinus && readPlus) return (in.surface[idx + stride] - in.surface[idx - stride]) * inv2Cell;
                    if (readPlus) return (in.surface[idx + stride] - in.surface[idx]) / g.cell;
                    if (readMinus) return (in.surface[idx] - in.surface[idx - stride]) / g.cell;
                    return 0.0;
                };
                const double sx = slope(West, East, 1), sz = slope(North, South, size_t(n));
                const double energySlope = core::exact::hypot(sx, sz);
                if (energySlope > 1e-8) {
                    const double wetDepth = g.waterDepth[idx];
                    const double manning = core::exact::pow(wetDepth, 2.0 / 3.0) * std::sqrt(energySlope) / kManningN;
                    const double speed = std::min({manning, qM3s / (g.cell * wetDepth), 6.5});
                    vx = -sx * speed / energySlope;
                    vz = -sz * speed / energySlope;
                    plume = clamp01(core::exact::log10(1.0 + qM3s * 0.25) * 0.42);
                }
            }
            if (retainedSea && hasMarineCurrent) {
                // A retained sea uses its own circulation and keeps inland
                // fetch and ice. Only the connected ocean carries the tide.
                const geometry::Vec3 direction = localUnitDir(in.anchor, g.originX + (x + 0.5) * g.cell,
                                                   g.originZ + (z + 0.5) * g.cell);
                auto tri = grid::locateTriangle(*in.planet.grid, direction, currentHint);
                currentHint = tri.v[0];
                if (ocean::restrictMarineTriangle(in.planet.ocean, in.planet.topography.elevation, in.surface[idx], tri)) {
                    geometry::Vec3 current{};
                    for (size_t k = 0; k < tri.v.size(); ++k)
                        current = current + in.planet.ocean.oceanCurrent[size_t(tri.v[k])] * tri.w[k];
                    const geometry::Vec3 local = geometry::ecefVectorToLocal(in.anchor, current - direction * dot(current, direction));
                    vx += local.x;
                    vz += local.z;
                }
            }
            const double incomingX = vx, incomingZ = vz;
            limitNormalFlow(g, {x, z}, vx, vz);

            g.velX[idx] = float(river ? vx : std::clamp(vx, -7.0, 7.0));
            g.velZ[idx] = float(river ? vz : std::clamp(vz, -7.0, 7.0));
            const double speed = core::exact::hypot(g.velX[idx], g.velZ[idx]);
            if (medium == WaterMedium::Fresh) {
                const double gravitySpeed = std::sqrt(kGravity * g.waterDepth[idx]);
                const double froude = speed / gravitySpeed;
                g.rapids[idx] = float(smoothstepD(0.8, 1.35, froude));
                // Air entrainment proxy from impinging flow at resolved dry/blocked
                // faces (Chanson 2009, credits/coasts.md). Use the blocked normal
                // component, before projection removes it from actual transport.
                const double impact = core::exact::hypot(incomingX - vx, incomingZ - vz);
                g.bankFoam[idx] = float(smoothstepD(0.35, 1.5, impact)
                    * smoothstepD(0.25, 0.95, impact / gravitySpeed));

                // Seasonal lake/river freezing (Stefan 1891; Ashton 1986): quiet banks freeze first while
                // fast turbulent channels remain open until deeper sub-zero temperatures.
                const double airLapse = 6.5e-3 * (in.surface[idx] - in.refElevM);
                const double meanLapse = 6.5e-3 * (in.surface[idx] - in.centerMacroElev);
                const double iceFlow = river ? length(in.cached.centers[idx].riverVelocity) : speed;
                const FreshwaterIce fIce = freshwaterIceState(
                    in.refAirTempC - airLapse, in.centerMeanC - meanLapse, river ? 0.0 : in.discharge[idx],
                    g.waterDepth[idx], retainedSea, iceFlow);
                if (fIce.cover > 0.0) {
                    g.iceCover[idx] = float(fIce.cover);
                    const float openFrac = float(1.0 - fIce.cover);
                    g.rapids[idx] *= openFrac;
                    g.bankFoam[idx] *= openFrac;
                    const float lidDrag = float(1.0 - 0.85 * fIce.cover);
                    g.velX[idx] *= lidDrag;
                    g.velZ[idx] *= lidDrag;
                }
            }
            if (medium != WaterMedium::Any) {
                const double sediment = bedSediment(in.cached.centers[idx].material, g.waterDepth[idx], speed);
                g.plumeTurbidity[idx] = float(1.0 - (1.0 - plume) * (1.0 - sediment));
            }
        }
    }
}

void advectPlumeAndVorticity(WaterFlowGrid& g) {
    const int n = g.size;
    const double inv2Cell = 1.0 / (2.0 * g.cell);
    // A plume can backtrace only through water. Dry terrain between source and destination
    // blocks the advection even when both endpoints belong to the same estuary.
    if (std::any_of(g.plumeTurbidity.begin(), g.plumeTurbidity.end(), [](float value) { return value > 0.0f; })) {
        const auto source = g.plumeTurbidity;
        auto next = source;
        for (int iter = 0; iter < 4; ++iter) {
            for (int z = 1; z < n - 1; ++z) {
                for (int x = 1; x < n - 1; ++x) {
                    const size_t idx = indexOf(g, {x, z});
                    if (g.waterBody[idx] == 0) continue;
                    const double sx = std::clamp(x - g.velX[idx] * 0.45, 0.0, double(n - 1));
                    const double sz = std::clamp(z - g.velZ[idx] * 0.45, 0.0, double(n - 1));
                    const int ix = std::min(int(sx), n - 2), iz = std::min(int(sz), n - 2);
                    const double fx = sx - ix, fz = sz - iz;
                    const double wx = g.originX + (x + 0.5) * g.cell;
                    const double wz = g.originZ + (z + 0.5) * g.cell;
                    const auto contribution = [&](FlowCell from, double weight) {
                        const size_t i = indexOf(g, from);
                        if (weight <= 0.0 || g.plumeTurbidity[i] <= 0.0f || g.waterBody[i] != g.waterBody[idx]) return 0.0;
                        const double fromX = g.originX + (from.x + 0.5) * g.cell;
                        const double fromZ = g.originZ + (from.z + 0.5) * g.cell;
                        return clearWaterRay(g, wx, wz, fromX, fromZ) ? weight * g.plumeTurbidity[i] : 0.0;
                    };
                    const double advected = contribution({ix, iz}, (1.0 - fx) * (1.0 - fz))
                        + contribution({ix + 1, iz}, fx * (1.0 - fz))
                        + contribution({ix, iz + 1}, (1.0 - fx) * fz)
                        + contribution({ix + 1, iz + 1}, fx * fz);
                    next[idx] = std::max({source[idx], g.plumeTurbidity[idx] * 0.80f, float(advected * 0.90)});
                }
            }
            g.plumeTurbidity.swap(next);
        }
    }

    // Curl describes rotation already in the resolved field. A depth-averaged
    // stencil supplies neither an unresolved core radius nor a free-surface
    // pressure gradient, so it does not spawn additional circulation or depressions.
    for (int z = 1; z < n - 1; ++z) {
        for (int x = 1; x < n - 1; ++x) {
            const size_t idx = indexOf(g, {x, z});
            if (g.openFaces[idx] != (West | East | North | South)) continue;
            const double dUzDx = double(g.velZ[idx + 1] - g.velZ[idx - 1]) * inv2Cell;
            const double dUxDz = double(g.velX[idx + size_t(n)] - g.velX[idx - size_t(n)]) * inv2Cell;
            g.vorticity[idx] = float(dUzDx - dUxDz);
        }
    }
}

} // namespace derivean::water
