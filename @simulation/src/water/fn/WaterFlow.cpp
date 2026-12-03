// Cohesive local water projection: wet geometry and connectivity, tidal/Ekman/river currents,
// estuarine plumes, freshwater ice lid, and terrain-aware point queries (762 lines).
// Building and sampling share wet faces for current and plume transport.
#include "water/fn/WaterFlow.hpp"
#include "core/fn/Exact.hpp"

#include "geometry/fn/Frame.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/fn/Marine.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "water/fn/FreshwaterIce.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::sim {
namespace {

constexpr double kGravity = 9.80665;
constexpr double kTwoPi = 6.28318530717958647692;
constexpr double kCoreShape = 1.15;
constexpr double kManningN = 0.035; // natural gravel/cobble river channel roughness (Chow 1959)

double clamp01(double v) { return std::clamp(v, 0.0, 1.0); }

double smoothstepD(double a, double b, double x) {
    const double t = clamp01((x - a) / (b - a));
    return t * t * (3.0 - 2.0 * t);
}

// Projects a world-space point (x, z) in local ENU onto the unit sphere S^2.
geometry::Vec3 localUnitDir(const geometry::TangentAnchor& anchor, double x, double z) {
    return normalized(anchor.up * anchor.radius + anchor.east * x + anchor.south * z);
}

struct FlowCell {
    int x;
    int z;
};

enum Face : uint8_t { West = 1, East = 2, North = 4, South = 8 };

struct Neighbor {
    FlowCell offset;
    Face face;
    Face reverse;
};

constexpr std::array<Neighbor, 4> neighbors{{
    {{-1, 0}, West, East}, {{1, 0}, East, West}, {{0, -1}, North, South}, {{0, 1}, South, North},
}};

FlowCell operator+(FlowCell a, FlowCell b) { return {a.x + b.x, a.z + b.z}; }

bool inside(const WaterFlowGrid& grid, FlowCell cell) {
    return cell.x >= 0 && cell.z >= 0 && cell.x < grid.size && cell.z < grid.size;
}

size_t indexOf(const WaterFlowGrid& grid, FlowCell cell) {
    return size_t(cell.z) * size_t(grid.size) + size_t(cell.x);
}

FlowCell cellAt(const WaterFlowGrid& grid, double x, double z) {
    return {int(std::floor((x - grid.originX) / grid.cell)),
            int(std::floor((z - grid.originZ) / grid.cell))};
}

bool hasWetGeometry(const WaterFlowGrid& grid) {
    const auto cells = size_t(grid.size) * size_t(grid.size);
    return grid.size > 1 && grid.cell > 0.0 && grid.waterBody.size() == cells
        && grid.medium.size() == cells && grid.openFaces.size() == cells && grid.waterDepth.size() == cells;
}

bool covered(const WaterFlowGrid& grid, double x, double z) {
    const double span = grid.size * grid.cell;
    return x >= grid.originX && x < grid.originX + span && z >= grid.originZ && z < grid.originZ + span;
}

bool allows(const WaterFlowGrid& grid, FlowCell cell, Face face) {
    return (grid.openFaces[indexOf(grid, cell)] & face) != 0;
}

bool matches(const WaterFlowGrid& grid, FlowCell cell, WaterMedium medium) {
    const size_t i = indexOf(grid, cell);
    return grid.waterBody[i] != 0 && (medium == WaterMedium::Any || grid.medium[i] == medium);
}

enum class WetOwner : uint8_t { Dry, Ocean, Lake, RetainedSea, River };

struct Surface {
    WetOwner owner{WetOwner::Dry};
    double height{ocean::DryWaterLevel};
};

WaterMedium wetMedium(WetOwner owner) {
    if (owner == WetOwner::Dry) return WaterMedium::Any;
    return owner == WetOwner::Ocean ? WaterMedium::Marine : WaterMedium::Fresh;
}

Surface wetSurface(const WaterFlowTerrain::Column& col, bool hasOcean, double sea) {
    const bool marine = hasOcean && col.oceanConnected && sea > col.ground;
    const bool fresh = col.freshwaterLevel > col.ground + 0.04;
    Surface wet;
    if (fresh && (!marine || col.freshwaterLevel > sea))
        wet = {col.marinePool ? WetOwner::RetainedSea : WetOwner::Lake, col.freshwaterLevel};
    else if (marine)
        wet = {WetOwner::Ocean, sea};
    // At a mouth or confluence there is one upper liquid boundary. Tide
    // applies to the ocean's candidate only, never to the river's own head.
    if (col.riverLevel != ocean::DryWaterLevel &&
        col.riverLevel > col.ground && col.riverLevel >= wet.height)
        return {WetOwner::River, col.riverLevel};
    return wet;
}

WaterFlowTerrain::Column terrainAt(const planet::Planet& planet, const geometry::TangentAnchor& anchor,
                                   double x, double z, int32_t& hint, double footprint) {
    const auto col = sampleSphereTerrain(planet, localUnitDir(anchor, x, z), &hint, footprint);
    return {col.ground, col.freshwaterLevel, col.riverDischarge, col.oceanConnected, col.surface, col.marinePool,
            col.riverLevel, col.riverVelocity};
}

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

bool sameAnchor(const geometry::TangentAnchor& a, const geometry::TangentAnchor& b) {
    const auto same = [](geometry::Vec3 u, geometry::Vec3 v) { return u.x == v.x && u.y == v.y && u.z == v.z; };
    return a.radius == b.radius && same(a.up, b.up) && same(a.east, b.east) && same(a.south, b.south);
}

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

// Limited local fetch along connected cardinal chords. Interpolate the inverse
// reach by the wind direction so a wind turn does not switch fetch abruptly.
void estimateInlandWindFetch(WaterFlowGrid& grid, double windX, double windZ) {
    const double directionSum = std::abs(windX) + std::abs(windZ);
    const double wx = directionSum > 1e-5 ? std::abs(windX) / directionSum : 0.5;
    const double wz = 1.0 - wx;
    const int sx = windX >= 0.0 ? 1 : -1;
    const int sz = windZ >= 0.0 ? 1 : -1;
    const Face xUpwind = sx > 0 ? West : East;
    const Face zUpwind = sz > 0 ? North : South;
    const int n = grid.size;
    constexpr float maxFetch = 192.0f;
    const float cell = float(grid.cell);
    std::vector<float> reachX(size_t(n) * size_t(n));
    std::vector<float> reachZ(size_t(n) * size_t(n));
    for (int j = 0; j < n; ++j) {
        const int z = sz > 0 ? j : n - 1 - j;
        for (int i = 0; i < n; ++i) {
            const int x = sx > 0 ? i : n - 1 - i;
            const FlowCell at{x, z};
            const size_t idx = indexOf(grid, at);
            if (grid.medium[idx] != WaterMedium::Fresh) continue;
            const float fromX = allows(grid, at, xUpwind) ? reachX[indexOf(grid, {x - sx, z})] : 0.0f;
            const float fromZ = allows(grid, at, zUpwind) ? reachZ[indexOf(grid, {x, z - sz})] : 0.0f;
            // A wet connection plus the half-cell to the local center. The half-cell
            // also keeps the wind-fetch estimate strictly positive at a bank.
            reachX[idx] = std::min(maxFetch, (fromX > 0.0f ? fromX + cell : 0.5f * cell));
            reachZ[idx] = std::min(maxFetch, (fromZ > 0.0f ? fromZ + cell : 0.5f * cell));
            grid.windFetch[idx] = float(1.0 / (wx / reachX[idx] + wz / reachZ[idx]));
        }
    }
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

} // namespace

WaterFlowGrid buildWaterFlowGrid(
    const planet::Planet& planet,
    geometry::Vec3 moonDir,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double seaLevel,
    double tideHeight,
    double springNeap,
    double windX,
    double windZ,
    double calendarSeconds,
    WaterFlowTerrain* terrain,
    core::Workers* pool,
    double refAirTempC,
    double refElevM) {
    WaterFlowGrid g{};
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && seaLevel > -50000.0;
    const bool hasRetainedSea = !hasOcean && planet.ocean.surfaceWater > 0.0 &&
        std::any_of(planet.ocean.marinePoolLevel.begin(), planet.ocean.marinePoolLevel.end(),
                    [](double height) { return height != ocean::DryWaterLevel; });
    if (!hasOcean && !hasRetainedSea && !planet.riverWater &&
        std::none_of(planet.hydrology.freshwaterLevel.begin(), planet.hydrology.freshwaterLevel.end(),
                     [](double height) { return height > -50000.0; })) return g;
    const int n = WaterFlowGridSize;
    const size_t cells = size_t(n) * size_t(n);
    g.size = n;
    g.cell = 8.0;
    g.originX = std::floor(centerX / g.cell) * g.cell - 0.5 * double(n) * g.cell;
    g.originZ = std::floor(centerZ / g.cell) * g.cell - 0.5 * double(n) * g.cell;

    WaterFlowTerrain scratch;
    auto& cached = terrain ? *terrain : scratch;
    int32_t hint = -1;
    if (!cached.hasPlanet || cached.planetSeed != planet.seed || cached.planetTime != planet.time
        || !sameAnchor(cached.anchor, anchor) || cached.originX != g.originX || cached.originZ != g.originZ
        || cached.centers.size() != cells || cached.midpoints.size() != 2 * cells) {
        cached.hasPlanet = true;
        cached.planetSeed = planet.seed;
        cached.planetTime = planet.time;
        cached.anchor = anchor;
        cached.originX = g.originX;
        cached.originZ = g.originZ;
        cached.centers.resize(cells);
        cached.midpoints.assign(2 * cells, std::nullopt);
        const auto sampleRows = [&](int zBegin, int zEnd) {
            int32_t rowHint = -1;
            for (int z = zBegin; z < zEnd; ++z) {
                const double wz = g.originZ + (z + 0.5) * g.cell;
                for (int x = 0; x < n; ++x) {
                    const double wx = g.originX + (x + 0.5) * g.cell;
                    cached.centers[size_t(z) * size_t(n) + size_t(x)] = terrainAt(planet, anchor, wx, wz, rowHint, g.cell * 0.65);
                }
            }
        };
        if (pool && pool->threads() > 1) {
            pool->parallelFor(n, sampleRows, 4);
        } else {
            sampleRows(0, n);
        }
    }

    g.bedDepth.assign(cells, -60.0f);
    g.waterDepth.assign(cells, 0.0f);
    g.medium.assign(cells, WaterMedium::Any);
    g.waterBody.assign(cells, 0);
    g.openFaces.assign(cells, 0);
    g.slopeX.assign(cells, 0.0f);
    g.slopeZ.assign(cells, 0.0f);
    g.plumeTurbidity.assign(cells, 0.0f);
    g.velX.assign(cells, 0.0f);
    g.velZ.assign(cells, 0.0f);
    g.vorticity.assign(cells, 0.0f);
    g.rapids.assign(cells, 0.0f);
    g.bankFoam.assign(cells, 0.0f);
    g.windFetch.assign(cells, 0.0f);
    g.iceCover.assign(cells, 0.0f);

    const double baseSea = seaLevel + tideHeight;
    const geometry::Vec3 centerDir = localUnitDir(anchor, centerX, centerZ);
    double centerMeanC = refAirTempC;
    double centerMacroElev = refElevM;
    if (planet.grid && planet.climate.temperature.size() == size_t(planet.grid->cells)) {
        const grid::TriangleSample cTri = grid::locateTriangle(*planet.grid, centerDir, -1);
        centerMeanC = grid::sampleField(planet.climate.temperature, cTri) - 273.15;
        if (planet.topography.elevation.size() == size_t(planet.grid->cells)) {
            centerMacroElev = grid::sampleField(planet.topography.elevation, cTri);
            // Ocean cells store SST in planet.temperature at sea level, never at submerged seabed elevation.
            if (hasOcean) centerMacroElev = std::max(centerMacroElev, seaLevel);
        }
    }
    const double sinLat = centerDir.z;
    // Steady linear drag regularizes wind drift as f approaches zero at the equator.
    // Complex mobility is proportional to (1 + i*f/r)/(1 + (f/r)^2).
    const double coriolisDrag = 2.0 * sinLat;
    const double ekmanGain = 0.024 / (1.0 + coriolisDrag * coriolisDrag);
    const double ekmanX = (windX - windZ * coriolisDrag) * ekmanGain;
    const double ekmanZ = (windZ + windX * coriolisDrag) * ekmanGain;

    // Force the semidiurnal approximation with the Moon's local hour angle, not play time.
    const geometry::SurfaceFrame frame = geometry::geographicFrame(centerDir);
    const geometry::Vec3 equator = normalized(geometry::Vec3{centerDir.x, centerDir.y, 0.0});
    const double moonEast = dot(moonDir, frame.first);
    const double moonMeridian = dot(moonDir, equator);
    const double phase = core::exact::hypot(moonEast, moonMeridian) > 1.0
        ? 2.0 * core::exact::atan2(-moonEast, moonMeridian)
        : kTwoPi * std::remainder(calendarSeconds, 44714.0) / 44714.0;
    const double tideAmp = hasOcean ? (0.28 + 0.42 * clamp01(springNeap)) * core::exact::hypot(centerDir.x, centerDir.y) : 0.0;
    const geometry::Vec3 tide = frame.first * (core::exact::cos(phase) * tideAmp)
        - frame.second * (core::exact::sin(phase) * tideAmp * 0.72 * std::clamp(2.0 * sinLat, -1.0, 1.0));
    const double tideUx = dot(tide, anchor.east), tideUz = dot(tide, anchor.south);

    std::vector<double> ground(cells, baseSea - 40.0);
    std::vector<double> surface(cells, 0.0);
    std::vector<double> discharge(cells, 0.0);
    std::vector<WetOwner> owner(cells);

    for (size_t idx = 0; idx < cells; ++idx) {
        const auto& col = cached.centers[idx];
        ground[idx] = col.ground;
        discharge[idx] = std::max(0.0, col.riverDischarge);
        if (hasOcean && col.oceanConnected) g.bedDepth[idx] = float(baseSea - col.ground);
        const Surface wet = wetSurface(col, hasOcean, baseSea);
        owner[idx] = wet.owner;
        g.medium[idx] = wetMedium(wet.owner);
        surface[idx] = wet.height;
        if (wet.owner != WetOwner::Dry) g.waterDepth[idx] = float(wet.height - col.ground);
    }

    // Standing water needs a shared liquid interval. Probe shallow faces and
    // rivers at their midpoint to catch dry ground between the 8 m centres.
    for (int z = 0; z < n; ++z) {
        for (int x = 0; x < n; ++x) {
            const FlowCell here{x, z};
            const size_t idx = indexOf(g, here);
            if (g.medium[idx] == WaterMedium::Any) continue;
            for (const size_t d : {1u, 3u}) {
                const auto& nb = neighbors[d];
                const FlowCell there = here + nb.offset;
                if (!inside(g, there)) continue;
                const size_t next = indexOf(g, there);
                if (g.medium[next] == WaterMedium::Any) continue;
                const bool retainedFace = owner[idx] == WetOwner::RetainedSea || owner[next] == WetOwner::RetainedSea;
                // A retained sea only shares a face at its standing head
                // with another inland cell. Ordinary estuaries use the wet interval.
                if (retainedFace && (owner[idx] != owner[next] || surface[idx] != surface[next])) continue;
                const bool riverHere = owner[idx] == WetOwner::River, riverThere = owner[next] == WetOwner::River;
                const bool channelFace = riverHere && riverThere;
                const double top = std::min(surface[idx], surface[next]);
                const double bottom = std::max(ground[idx], ground[next]);
                if (top <= bottom && !channelFace) continue;
                if (top - bottom < 24.0 || g.medium[idx] != g.medium[next] || riverHere || riverThere) {
                    auto& column = cached.midpoints[idx * 2 + (d == 3u)];
                    if (!column) {
                        const double wx = g.originX + (x + 0.5 + 0.5 * nb.offset.x) * g.cell;
                        const double wz = g.originZ + (z + 0.5 + 0.5 * nb.offset.z) * g.cell;
                        column = terrainAt(planet, anchor, wx, wz, hint, 0.0);
                    }
                    const Surface mid = wetSurface(*column, hasOcean, baseSea);
                    if (mid.owner == WetOwner::Dry) continue;
                    if (retainedFace && (mid.owner != WetOwner::RetainedSea || mid.height != top)) continue;
                    // A sloping channel can be wet at the face even when
                    // the elevations of its two centre intervals are disjoint.
                    const bool connectedChannel = channelFace && mid.owner == WetOwner::River;
                    if (!connectedChannel && std::min(mid.height, top) <= std::max(column->ground, bottom)) continue;
                }
                g.openFaces[idx] |= nb.face;
                g.openFaces[next] |= nb.reverse;
            }
        }
    }

    std::vector<FlowCell> queue;
    queue.reserve(cells);
    uint16_t body = 0;
    for (int z = 0; z < n; ++z) {
        for (int x = 0; x < n; ++x) {
            const size_t idx = indexOf(g, {x, z});
            if (g.medium[idx] == WaterMedium::Any || g.waterBody[idx] != 0) continue;
            g.waterBody[idx] = ++body;
            queue.assign(1, {x, z});
            for (size_t i = 0; i < queue.size(); ++i) {
                const FlowCell here = queue[i];
                for (const auto& nb : neighbors) {
                    if (!allows(g, here, nb.face)) continue;
                    const FlowCell there = here + nb.offset;
                    auto& label = g.waterBody[indexOf(g, there)];
                    if (label != 0) continue;
                    label = body;
                    queue.push_back(there);
                }
            }
        }
    }

    if (std::find(g.medium.begin(), g.medium.end(), WaterMedium::Fresh) != g.medium.end()) {
        estimateInlandWindFetch(g, windX, windZ);
    }

    // 2. Compute smooth C^1 uphill terrain gradients (Snell refraction normal & Manning slope) + local flow velocities.
    const double inv2Cell = 1.0 / (2.0 * g.cell);
    const bool hasMarineCurrent = planet.ocean.surfaceWater > 0.0 && planet.grid &&
        planet.ocean.oceanCurrent.size() == size_t(planet.grid->cells);
    int32_t currentHint = -1;
    for (int z = 0; z < n; ++z) {
        const int zm = std::max(0, z - 1), zp = std::min(n - 1, z + 1);
        for (int x = 0; x < n; ++x) {
            const int xm = std::max(0, x - 1), xp = std::min(n - 1, x + 1);
            const size_t idx = size_t(z) * size_t(n) + size_t(x);
            const double gx = (ground[size_t(z) * size_t(n) + size_t(xp)] - ground[size_t(z) * size_t(n) + size_t(xm)]) * inv2Cell;
            const double gz = (ground[size_t(zp) * size_t(n) + size_t(x)] - ground[size_t(zm) * size_t(n) + size_t(x)]) * inv2Cell;
            g.slopeX[idx] = float(gx);
            g.slopeZ[idx] = float(gz);

            const double depth = double(g.bedDepth[idx]);
            const double slopeMag = core::exact::hypot(gx, gz);
            double vx = 0.0, vz = 0.0;
            double plume = 0.0;

            const auto medium = g.medium[idx];
            const bool river = owner[idx] == WetOwner::River;
            const bool retainedSea = owner[idx] == WetOwner::RetainedSea;
            if (river) {
                const geometry::Vec3 velocity = geometry::ecefVectorToLocal(anchor, cached.centers[idx].riverVelocity);
                vx = velocity.x;
                vz = velocity.z;
            } else if (medium == WaterMedium::Marine) {
                // Ocean Ekman + tidal shelf current, accelerated by Bernoulli continuity in shallow/constricted channels
                // and projected tangentially along coastlines (no-penetration boundary condition U . n = 0).
                const double dSafe = std::max(0.35, depth);
                const double straitBoost = 1.0 + 2.4 * smoothstepD(28.0, 2.5, dSafe) * smoothstepD(0.015, 0.14, slopeMag);
                const double shallowDrag = smoothstepD(0.05, 2.2, depth);
                vx = (ekmanX + tideUx * straitBoost) * shallowDrag;
                vz = (ekmanZ + tideUz * straitBoost) * shallowDrag;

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
            const double qM3s = discharge[idx] / 31557600.0;
            if (!river && qM3s > 0.05 && medium == WaterMedium::Fresh) {
                const FlowCell here{x, z};
                const auto slope = [&](Face minus, Face plus, size_t stride) {
                    const bool readMinus = allows(g, here, minus) && owner[idx - stride] != WetOwner::River;
                    const bool readPlus = allows(g, here, plus) && owner[idx + stride] != WetOwner::River;
                    if (readMinus && readPlus) return (surface[idx + stride] - surface[idx - stride]) * inv2Cell;
                    if (readPlus) return (surface[idx + stride] - surface[idx]) / g.cell;
                    if (readMinus) return (surface[idx] - surface[idx - stride]) / g.cell;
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
                const geometry::Vec3 direction = localUnitDir(anchor, g.originX + (x + 0.5) * g.cell,
                                                   g.originZ + (z + 0.5) * g.cell);
                auto tri = grid::locateTriangle(*planet.grid, direction, currentHint);
                currentHint = tri.v[0];
                if (ocean::restrictMarineTriangle(planet, surface[idx], tri)) {
                    geometry::Vec3 current{};
                    for (size_t k = 0; k < tri.v.size(); ++k)
                        current = current + planet.ocean.oceanCurrent[size_t(tri.v[k])] * tri.w[k];
                    const geometry::Vec3 local = geometry::ecefVectorToLocal(anchor, current - direction * dot(current, direction));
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
                const double airLapse = 6.5e-3 * (surface[idx] - refElevM);
                const double meanLapse = 6.5e-3 * (surface[idx] - centerMacroElev);
                const double iceFlow = river ? length(cached.centers[idx].riverVelocity) : speed;
                const FreshwaterIce fIce = freshwaterIceState(
                    refAirTempC - airLapse, centerMeanC - meanLapse, river ? 0.0 : discharge[idx],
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
                const double sediment = bedSediment(cached.centers[idx].material, g.waterDepth[idx], speed);
                g.plumeTurbidity[idx] = float(1.0 - (1.0 - plume) * (1.0 - sediment));
            }
        }
    }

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
    return g;
}

WaterFlowGrid buildWaterFlowGrid(
    const SphereWorld& world,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double seaLevel,
    double tideHeight,
    double springNeap,
    double windX,
    double windZ,
    double calendarSeconds,
    WaterFlowTerrain* terrain,
    core::Workers* pool,
    double refAirTempC,
    double refElevM) {
    return buildWaterFlowGrid(
        world.planet, world.sky.moon, anchor, centerX, centerZ, seaLevel, tideHeight,
        springNeap, windX, windZ, calendarSeconds, terrain, pool, refAirTempC, refElevM);
}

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

} // namespace derivean::sim
