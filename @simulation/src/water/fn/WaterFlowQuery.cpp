#include "water/fn/WaterFlowInternal.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::water {
namespace {

// A regularized rational core (Vatistas et al. 1991, n = 1). Deriving v_theta from the
// same tapered height gradient enforces g*d(eta)/dr = v_theta^2/r in the base flow.
void addVortex(WaterVortexSample& value, const WaterVortex& vortex, double x, double z) {
    const double dx = x - vortex.x, dz = z - vortex.z;
    const double rc = std::max(1.5, vortex.coreRadius);
    const double r2 = dx * dx + dz * dz;
    if (r2 >= 36.0 * rc * rc) return;
    const double r = std::sqrt(r2);
    const double u = r2 / (rc * rc);
    const double end = clamp01(6.0 - r / rc);
    const double taper = end * end * (3.0 - 2.0 * end);
    const double taperSlope = 6.0 * end * (1.0 - end) / rc;
    const double den = 1.0 + kCoreShape * u;
    const double depth = std::max(0.0, vortex.depression);
    value.funnelDrop += depth * taper / den;
    value.downPull += vortex.suction * 0.85 * core::exact::exp(-u * 1.2) * taper;
    if (r <= 1e-8) return;

    const double ux = dx / r, uz = dz / r;
    const double slope = depth * ((2.0 * kCoreShape * r * taper / (rc * rc * den * den)) + taperSlope / den);
    const double swirl = vortex.circulation != 0.0 ? std::copysign(std::sqrt(kGravity * r * slope), vortex.circulation) : 0.0;
    const double intake = vortex.suction * core::exact::exp(-u * 0.35) * smoothstepD(0.0, 0.35, r / rc) * taper;
    value.slopeX += ux * slope;
    value.slopeZ += uz * slope;
    value.velX += -uz * swirl - ux * intake;
    value.velZ += ux * swirl - uz * intake;
}

} // namespace

// Supercover of the ray: at a grid corner both adjacent faces must pass. This also
// rejects a straight shortcut through a headland joining two points of the same bay.
bool clearWaterRay(const WaterFlowGrid& grid, double x, double z, double endX, double endZ) {
    FlowCell cell = cellAt(grid, x, z);
    const FlowCell end = cellAt(grid, endX, endZ);
    if (!inside(grid, cell) || !inside(grid, end)) return false;
    const double dx = endX - x, dz = endZ - z;
    const int sx = dx >= 0.0 ? 1 : -1, sz = dz >= 0.0 ? 1 : -1;
    const Face xf = sx > 0 ? East : West, zf = sz > 0 ? South : North;
    const double inf = std::numeric_limits<double>::infinity();
    const double xStep = dx != 0.0 ? grid.cell / std::abs(dx) : inf;
    const double zStep = dz != 0.0 ? grid.cell / std::abs(dz) : inf;
    double xt = dx != 0.0 ? (grid.originX + (cell.x + (sx > 0)) * grid.cell - x) / dx : inf;
    double zt = dz != 0.0 ? (grid.originZ + (cell.z + (sz > 0)) * grid.cell - z) / dz : inf;
    while (cell.x != end.x || cell.z != end.z) {
        if (cell.x == end.x) xt = inf;
        if (cell.z == end.z) zt = inf;
        if (std::abs(xt - zt) <= 1e-10) {
            if (!allows(grid, cell, xf) || !allows(grid, cell, zf)
                || !allows(grid, {cell.x + sx, cell.z}, zf) || !allows(grid, {cell.x, cell.z + sz}, xf)) return false;
            cell = {cell.x + sx, cell.z + sz};
            xt += xStep;
            zt += zStep;
        } else if (xt < zt) {
            if (!allows(grid, cell, xf)) return false;
            cell.x += sx;
            xt += xStep;
        } else {
            if (!allows(grid, cell, zf)) return false;
            cell.z += sz;
            zt += zStep;
        }
    }
    return true;
}

void limitNormalFlow(const WaterFlowGrid& grid, FlowCell cell, double& vx, double& vz) {
    if ((vx < 0.0 && cell.x > 0 && !allows(grid, cell, West))
        || (vx > 0.0 && cell.x + 1 < grid.size && !allows(grid, cell, East))) vx = 0.0;
    if ((vz < 0.0 && cell.z > 0 && !allows(grid, cell, North))
        || (vz > 0.0 && cell.z + 1 < grid.size && !allows(grid, cell, South))) vz = 0.0;
}

void limitPointFlow(const WaterFlowGrid& grid, FlowCell cell, double x, double z, double& vx, double& vz) {
    limitNormalFlow(grid, cell, vx, vz);
    const double insideX = (x - grid.originX) / grid.cell - cell.x;
    const double insideZ = (z - grid.originZ) / grid.cell - cell.z;
    // The closed face itself has zero normal velocity in both signs.
    if (cell.x > 0 && !allows(grid, cell, West)) vx *= clamp01(2.0 * insideX);
    if (cell.x + 1 < grid.size && !allows(grid, cell, East)) vx *= clamp01(2.0 * (1.0 - insideX));
    if (cell.z > 0 && !allows(grid, cell, North)) vz *= clamp01(2.0 * insideZ);
    if (cell.z + 1 < grid.size && !allows(grid, cell, South)) vz *= clamp01(2.0 * (1.0 - insideZ));
}

void evalVorticesAt(
    const std::vector<WaterVortex>& vortices,
    double x,
    double z,
    double& outFunnelDrop,
    double& outVx,
    double& outVz,
    double& outDownPull,
    core::Vec2* outSlope,
    uint16_t expectedBody) {
    WaterVortexSample value{};
    for (const auto& vortex : vortices) {
        if (expectedBody == std::numeric_limits<uint16_t>::max() || vortex.waterBody == expectedBody) {
            addVortex(value, vortex, x, z);
        }
    }
    outFunnelDrop = value.funnelDrop;
    outVx = value.velX;
    outVz = value.velZ;
    outDownPull = value.downPull;
    if (outSlope) *outSlope = {value.slopeX, value.slopeZ};
}

WaterVortexSample sampleWaterVortices(const WaterFlowGrid& grid, double x, double z, WaterMedium expected) {
    WaterVortexSample value{};
    if (grid.vortices.empty() || !hasWetGeometry(grid) || !covered(grid, x, z)) return value;
    const FlowCell cell = cellAt(grid, x, z);
    if (!inside(grid, cell) || !matches(grid, cell, expected)) return value;
    const size_t i = indexOf(grid, cell);
    for (const auto& vortex : grid.vortices) {
        const double dx = x - vortex.x, dz = z - vortex.z;
        const double radius = 6.0 * std::max(1.5, vortex.coreRadius);
        if (dx * dx + dz * dz >= radius * radius || vortex.waterBody != grid.waterBody[i]) continue;
        if (clearWaterRay(grid, x, z, vortex.x, vortex.z)) addVortex(value, vortex, x, z);
    }
    limitPointFlow(grid, cell, x, z, value.velX, value.velZ);
    return value;
}

WaterFlowSample sampleWaterFlow(const WaterFlowGrid& grid, double x, double z, WaterMedium expected) {
    WaterFlowSample s{};
    if (!hasWetGeometry(grid) || !covered(grid, x, z)) return s;
    const int n = grid.size;
    const FlowCell cell = cellAt(grid, x, z);
    if (!inside(grid, cell)) return s;
    const double fx = std::clamp((x - grid.originX) / grid.cell - 0.5, 0.0, double(n - 1));
    const double fz = std::clamp((z - grid.originZ) / grid.cell - 0.5, 0.0, double(n - 1));
    const int ix = std::min(int(fx), n - 2), iz = std::min(int(fz), n - 2);
    const double ax = fx - ix, az = fz - iz;
    const std::array<FlowCell, 4> corners{{{ix, iz}, {ix + 1, iz}, {ix, iz + 1}, {ix + 1, iz + 1}}};
    const std::array<double, 4> weights{(1.0 - ax) * (1.0 - az), ax * (1.0 - az), (1.0 - ax) * az, ax * az};
    s.valid = true;
    s.bedDepth = 0.0;
    for (size_t k = 0; k < corners.size(); ++k) {
        const size_t i = indexOf(grid, corners[k]);
        const double weight = weights[k];
        s.bedDepth += weight * grid.bedDepth[i];
        s.slopeX += weight * grid.slopeX[i];
        s.slopeZ += weight * grid.slopeZ[i];
    }
    if (!matches(grid, cell, expected)) return s;
    const size_t base = indexOf(grid, cell);
    s.medium = grid.medium[base];
    s.waterBody = grid.waterBody[base];
    double total = 0.0;
    for (size_t k = 0; k < corners.size(); ++k) {
        const size_t i = indexOf(grid, corners[k]);
        if (weights[k] <= 0.0 || grid.waterBody[i] != s.waterBody || grid.medium[i] != s.medium) continue;
        const double cx = grid.originX + (corners[k].x + 0.5) * grid.cell;
        const double cz = grid.originZ + (corners[k].z + 0.5) * grid.cell;
        if (!clearWaterRay(grid, x, z, cx, cz)) continue;
        const double weight = weights[k];
        total += weight;
        s.waterDepth += weight * grid.waterDepth[i];
        s.plumeTurbidity += weight * grid.plumeTurbidity[i];
        s.velX += weight * grid.velX[i];
        s.velZ += weight * grid.velZ[i];
        s.vorticity += weight * grid.vorticity[i];
        s.rapids += weight * grid.rapids[i];
        if (i < grid.iceCover.size()) s.iceCover += weight * grid.iceCover[i];
    }
    if (total > 0.0) {
        s.waterDepth /= total;
        s.plumeTurbidity /= total;
        s.velX /= total;
        s.velZ /= total;
        s.vorticity /= total;
        s.rapids /= total;
        s.iceCover /= total;
    }
    limitPointFlow(grid, cell, x, z, s.velX, s.velZ);
    const auto vortex = sampleWaterVortices(grid, x, z, expected);
    s.funnelDrop = vortex.funnelDrop;
    s.velX += vortex.velX;
    s.velZ += vortex.velZ;
    s.downPull = vortex.downPull;
    return s;
}

} // namespace derivean::water
