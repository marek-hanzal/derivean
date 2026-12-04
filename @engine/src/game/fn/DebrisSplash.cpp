// Swept contact, ordering and the sparse surface query share one motion model (~349 lines).
#include "game/fn/DebrisSplash.hpp"

#include "game/type/Player.hpp"
#include "planet/fn/WorldSnapshot.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean {
namespace {

using geometry::Vec3;
using Axes = std::array<Vec3, 3>;
constexpr Axes WorldAxes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
constexpr double HalfVoxel = double(VoxelSize) / 2;
constexpr double HalfDiagonal = std::numbers::sqrt3 * HalfVoxel;
constexpr double MinImpactSpeed = 0.5;
constexpr double MinImpactEnergy = 20.0;

Vec3 vector(Position p) { return {p[0], p[1], p[2]}; }
Vec3 vector(JPH::Vec3 v) { return {v.GetX(), v.GetY(), v.GetZ()}; }
JPH::Quat quaternion(Rotation q) { return {q[0], q[1], q[2], q[3]}; }

Vec3 rotate(const Axes& axes, Vec3 v) {
    return axes[0] * v.x + axes[1] * v.y + axes[2] * v.z;
}

Axes rotationAxes(Rotation q) {
    const Vec3 v{q[0], q[1], q[2]};
    const double w = q[3];
    const double scale = 2.0 / (geometry::dot(v, v) + w * w);
    const auto turn = [&](Vec3 axis) {
        const Vec3 t = geometry::cross(v, axis) * scale;
        return axis + t * w + geometry::cross(v, t);
    };
    return {turn(WorldAxes[0]), turn(WorldAxes[1]), turn(WorldAxes[2])};
}

struct Sweep {
    Vec3 localCenter;
    Vec3 center0;
    Vec3 centerDelta;
    Axes start;
    Vec3 axis;
    double angle;
    double radius;

    Vec3 center(double t) const { return center0 + centerDelta * t; }

    Axes axes(double t) const {
        if (angle == 0.0 || t == 0.0) return start;
        const double s = std::sin(angle * t);
        const double c = std::cos(angle * t);
        const auto turn = [&](Vec3 a) {
            const Vec3 along = axis * geometry::dot(axis, a);
            return along + (a - along) * c + geometry::cross(axis, a) * s;
        };
        return {turn(start[0]), turn(start[1]), turn(start[2])};
    }
};

Sweep makeSweep(const DebrisBody& body, const Pose& pose) {
    const JPH::Quat start = quaternion(body.prevPose.rotation);
    const JPH::Quat end = quaternion(pose.rotation);
    const JPH::Quat delta = (end * start.Conjugated()).EnsureWPositive();
    const JPH::Vec3 xyz = delta.GetXYZ();
    const float sine = xyz.Length();
    const Vec3 localCenter = vector(body.localCenterOfMass);
    const Axes axes = rotationAxes(body.prevPose.rotation);
    const Vec3 center0 = vector(body.prevPose.position) + rotate(axes, localCenter);
    const Vec3 center1 = vector(pose.position) + rotate(rotationAxes(pose.rotation), localCenter);
    const Cell size = body.piece.voxels.bounds.size();
    const double radius = geometry::length({
        std::max(localCenter.x, size.x * double(VoxelSize) - localCenter.x),
        std::max(localCenter.y, size.y * double(VoxelSize) - localCenter.y),
        std::max(localCenter.z, size.z * double(VoxelSize) - localCenter.z),
    });
    return {localCenter, center0, center1 - center0, axes,
            sine > 5e-7f ? geometry::normalized(vector(xyz)) : WorldAxes[0],
            sine > 5e-7f ? 2.0 * std::atan2(double(sine), double(delta.GetW())) : 0.0, radius};
}

double sagitta(double radius, double angle) {
    const double s = std::sin(angle / 4);
    return 2 * radius * s * s;
}

// Dynamic separating-axis test for a translating OBB and a stationary axis-aligned
// rectangle or box (Ericson 2004 §§4.4.1, 5.5.8, docs/credits/libraries.md).
std::optional<double> sweptBox(Vec3 start, Vec3 end, const Axes& axes, Vec3 target, Vec3 half) {
    const Vec3 relative = start - target;
    const Vec3 motion = end - start;
    double enter = 0.0, exit = 1.0;
    const auto clip = [&](Vec3 axis) {
        if (geometry::dot(axis, axis) < 1e-12) return true;
        const double radius = half.x * std::abs(axis.x) + half.y * std::abs(axis.y) + half.z * std::abs(axis.z)
            + HalfVoxel * (std::abs(geometry::dot(axis, axes[0])) + std::abs(geometry::dot(axis, axes[1]))
                           + std::abs(geometry::dot(axis, axes[2])));
        const double from = geometry::dot(relative, axis);
        const double travel = geometry::dot(motion, axis);
        if (std::abs(travel) < 1e-12) return std::abs(from) <= radius;
        double a = (-radius - from) / travel, b = (radius - from) / travel;
        if (a > b) std::swap(a, b);
        enter = std::max(enter, a);
        exit = std::min(exit, b);
        return enter <= exit;
    };
    for (Vec3 axis : WorldAxes)
        if (!clip(axis)) return std::nullopt;
    for (Vec3 axis : axes)
        if (!clip(axis)) return std::nullopt;
    for (Vec3 a : WorldAxes)
        for (Vec3 b : axes)
            if (!clip(geometry::cross(a, b))) return std::nullopt;
    return enter;
}

std::optional<double> rotatingHit(const Sweep& sweep, Vec3 cell, Vec3 surface, Vec3 half,
                                  double first, double last, Vec3 start, Vec3 end, int depth) {
    const double mid = (first + last) / 2;
    const Axes axes = sweep.axes(mid);
    const Vec3 center = sweep.center(mid) + rotate(axes, cell);
    const double angle = sweep.angle * (last - first);
    // Enclose both the deviation of the centre arc from its chord and the turn of the cube
    // about its own centre. Confirm actual overlap in the final time interval.
    const double pad = sagitta(geometry::length(cell), angle) + 2 * HalfDiagonal * std::sin(angle / 4);
    if (!sweptBox(start, end, axes, surface, half + Vec3{pad, pad, pad})) return std::nullopt;
    if (sweptBox(start, start, sweep.axes(first), surface, half)) return first;
    if (depth == 0) {
        if (sweptBox(center, center, axes, surface, half)) return mid;
        if (sweptBox(end, end, sweep.axes(last), surface, half)) return last;
        return std::nullopt;
    }
    if (auto left = rotatingHit(sweep, cell, surface, half, first, mid, start, center, depth - 1))
        return left;
    return rotatingHit(sweep, cell, surface, half, mid, last, center, end, depth - 1);
}

struct TimedHit {
    double fraction;
    DebrisSplash splash;
};

// Clip the wet rectangle by the six faces of the voxel at the contact time.
std::optional<Vec3> contactPoint(Vec3 cell, const Axes& axes, Vec3 surface) {
    std::array<Vec3, 10> polygon{{
        {-HalfVoxel, 0, -HalfVoxel}, {HalfVoxel, 0, -HalfVoxel},
        {HalfVoxel, 0, HalfVoxel}, {-HalfVoxel, 0, HalfVoxel},
    }};
    size_t count = 4;
    for (Vec3 axis : axes) {
        for (int sign : {-1, 1}) {
            const Vec3 normal = axis * sign;
            const double limit = HalfVoxel + geometry::dot(normal, cell - surface) + 1e-8;
            std::array<Vec3, 10> clipped;
            size_t next = 0;
            Vec3 previous = polygon[count - 1];
            double before = geometry::dot(normal, previous) - limit;
            for (size_t i = 0; i < count; ++i) {
                const Vec3 current = polygon[i];
                const double after = geometry::dot(normal, current) - limit;
                if ((before < 0 && after > 0) || (before > 0 && after < 0))
                    clipped[next++] = previous + (current - previous) * (before / (before - after));
                if (after <= 0) clipped[next++] = current;
                previous = current;
                before = after;
            }
            if (!next) return std::nullopt;
            std::copy_n(clipped.begin(), next, polygon.begin());
            count = next;
        }
    }
    Vec3 centroid{};
    for (size_t i = 0; i < count; ++i) centroid = centroid + polygon[i];
    return surface + centroid * (1.0 / double(count));
}

void testSurface(const DebrisBody& body, const Sweep& sweep, Vec3 surface, double first,
                 double step, std::optional<TimedHit>& best) {
    const double last = best ? best->fraction : 1.0;
    if (first > last) return;
    const Vec3 half{HalfVoxel, 0.0, HalfVoxel};
    const Bounds piece = body.piece.voxels.bounds;
    const Axes firstAxes = sweep.axes(first), lastAxes = sweep.axes(last);
    const Vec3 center0 = sweep.center(first), center1 = sweep.center(last);
    const Vec3 d0 = surface - center0, d1 = surface - center1;
    const double arc = sweep.angle * (last - first);
    // Error bound for interpolating the inverse rotation of a fixed world point.
    // Its second derivative includes both the turn and the body's translation.
    const double distance = std::max(geometry::length(d0), geometry::length(d1)) + std::numbers::sqrt2 * HalfVoxel;
    const double pad = arc * (arc * distance + 2 * geometry::length(center1 - center0)) / 8;
    Cell low{}, high{};
    const auto range = [&](size_t axis, double offset, int mn, int mx, int& lo, int& hi) {
        const Vec3 a = firstAxes[axis], b = lastAxes[axis];
        const double pa = geometry::dot(a, d0), pb = geometry::dot(b, d1);
        const double ha = HalfVoxel * (std::abs(a.x) + std::abs(a.z));
        const double hb = HalfVoxel * (std::abs(b.x) + std::abs(b.z));
        lo = std::max(mn, mn + int(std::floor((std::min(pa - ha, pb - hb) + offset - pad) / VoxelSize)));
        hi = std::min(mx - 1, mn + int(std::floor((std::max(pa + ha, pb + hb) + offset + pad) / VoxelSize)));
    };
    range(0, sweep.localCenter.x, piece.min.x, piece.max.x, low.x, high.x);
    range(1, sweep.localCenter.y, piece.min.y, piece.max.y, low.y, high.y);
    range(2, sweep.localCenter.z, piece.min.z, piece.max.z, low.z, high.z);

    for (int y = low.y; y <= high.y; ++y)
        for (int z = low.z; z <= high.z; ++z)
            for (int x = low.x; x <= high.x; ++x) {
                if (body.piece.voxels[{x, y, z}] == Material::Air) continue;
                const Vec3 cell = vector(cellCenter(Cell{x, y, z} - piece.min)) - sweep.localCenter;
                const Vec3 start = center0 + rotate(firstAxes, cell);
                const Vec3 end = center1 + rotate(lastAxes, cell);
                const double bottom = start.y - HalfVoxel * (std::abs(firstAxes[0].y)
                    + std::abs(firstAxes[1].y) + std::abs(firstAxes[2].y));
                const bool touchesFromAbove = bottom >= surface.y - 1e-8;
                std::optional<double> hit;
                if (sweep.angle == 0.0) {
                    if (const auto t = sweptBox(start, end, firstAxes, surface, half))
                        hit = first + *t * (last - first);
                } else if (first > 0.0 || touchesFromAbove || !sweptBox(start, start, firstAxes, surface, half)) {
                    // At most eight subdivisions. Shorter intervals inherit the same
                    // time tolerance, independent of the order in which we find surfaces.
                    const int depth = std::max(0, int(std::ceil(std::log2(std::max(1.0, (last - first) * 256)))));
                    hit = rotatingHit(sweep, cell, surface, half, first, last, start, end, depth);
                }
                if (!hit || (*hit <= 1e-9 && !touchesFromAbove) || (best && *hit >= best->fraction)) continue;
                const Axes impactAxes = sweep.angle == 0.0 ? firstAxes : sweep.axes(*hit);
                const Vec3 center = sweep.center(*hit);
                const auto contact = contactPoint(center + rotate(impactAxes, cell), impactAxes, surface);
                if (!contact) continue;
                const Vec3 travel = sweep.centerDelta
                    + geometry::cross(sweep.axis * sweep.angle, *contact - center);
                const double speed = -travel.y / step;
                const double energy = 0.5 * body.mass * speed * speed;
                if (speed >= MinImpactSpeed && energy >= MinImpactEnergy)
                    best = TimedHit{*hit, {{contact->x, contact->y, contact->z}, energy}};
            }
}

void findVoxelSplash(const Game& game, const DebrisBody& body, const Sweep& sweep,
                     Position lo, Position hi, double step, std::optional<TimedHit>& best) {
    if (game.water.chunks.empty()) return;
    // Include the cell under a full-height interface whose upper face lies exactly at lo.
    const Cell low = cellAt({lo[0], lo[1] - VoxelSize, lo[2]});
    const Cell high = cellAt(hi);
    const Cell chunkLow = chunkOf(low), chunkHigh = chunkOf(high);
    bool hasWater = false;
    for (int y = chunkLow.y; y <= chunkHigh.y && !hasWater; ++y)
        for (int z = chunkLow.z; z <= chunkHigh.z && !hasWater; ++z)
            for (int x = chunkLow.x; x <= chunkHigh.x && !hasWater; ++x)
                hasWater = game.water.chunks.contains({x, y, z});
    if (!hasWater) return;

    const bool flatRotation = sweep.angle == 0.0 || (sweep.axis.x == 0.0 && sweep.axis.z == 0.0);
    const double down = -sweep.centerDelta.y;
    const double sag = sagitta(sweep.radius, sweep.angle);
    const double near = std::max(std::abs(body.prevLo[1]), std::abs(lo[1]));
    // The physics AABB uses float coordinates. Account for its rounding when
    // pruning a contact by height before entering the double-precision sweep.
    const double heightTolerance = std::numeric_limits<float>::epsilon() * std::max(1.0, near);
    double flatBottom = sweep.center0.y;
    if (flatRotation) {
        const Axes axes = sweep.axes(0);
        const Cell size = body.piece.voxels.bounds.size();
        flatBottom -= rotate(axes, sweep.localCenter).y;
        flatBottom += std::min(0.0, axes[0].y * size.x * VoxelSize)
                    + std::min(0.0, axes[1].y * size.y * VoxelSize)
                    + std::min(0.0, axes[2].y * size.z * VoxelSize);
    }
    const Cell tileLow = tileOf(low), tileHigh = tileOf(high);
    for (int ty = tileLow.y; ty <= tileHigh.y; ++ty)
        for (int tz = tileLow.z; tz <= tileHigh.z; ++tz)
            for (int tx = tileLow.x; tx <= tileHigh.x; ++tx) {
                const Cell tile{tx, ty, tz};
                const auto it = game.water.bricks.find(tile);
                if (it == game.water.bricks.end() || !it->second.wet) continue;
                const Cell base = tile * VoxelsPerMeter;
                const Cell min{std::max(low.x, base.x), std::max(low.y, base.y), std::max(low.z, base.z)};
                const Cell max{std::min(high.x, base.x + VoxelsPerMeter - 1),
                               std::min(high.y, base.y + VoxelsPerMeter - 1),
                               std::min(high.z, base.z + VoxelsPerMeter - 1)};
                for (int y = max.y; y >= min.y; --y)
                    for (int z = min.z; z <= max.z; ++z)
                        for (int x = min.x; x <= max.x; ++x) {
                            const Cell cell{x, y, z};
                            const Cell offset = cell - base;
                            const int amount = int(it->second.amount[size_t(
                                (offset.y * VoxelsPerMeter + offset.z) * VoxelsPerMeter + offset.x)]);
                            if (!amount) continue;
                            const double height = (y + double(amount) / WaterUnits) * VoxelSize;
                            if (height < lo[1] || height > hi[1]) continue;
                            const double fromBottom = flatBottom - height;
                            const double earliest = flatRotation && down > 0.0 ? fromBottom / down : 0.0;
                            constexpr double TimeTolerance = 1e-7;
                            if (best && flatRotation && earliest >= best->fraction - TimeTolerance) continue;
                            if (earliest > 1.0) continue;
                            if (best && !flatRotation) {
                                // Every point stays within sag of the chord of its
                                // endpoint positions, including the vertical coordinate.
                                const double minY = body.prevLo[1] * (1 - best->fraction)
                                    + (lo[1] + sag) * best->fraction - sag;
                                if (std::min(body.prevLo[1], minY) - heightTolerance > height) continue;
                            }
                            if (!exposedWaterTop(game.water, game.world, cell, amount)) continue;
                            const double first = earliest > 0.0 && sweep.angle != 0.0
                                ? std::min(1.0, earliest + TimeTolerance / 4)
                                : std::max(0.0, earliest - TimeTolerance);
                            testSurface(body, sweep, {(x + 0.5) * VoxelSize, height, (z + 0.5) * VoxelSize},
                                        first, step, best);
                        }
            }
}

} // namespace

std::optional<DebrisSplash> findDebrisSplash(Game& game, const DebrisBody& body,
                                           const Pose& pose, Position lo, Position hi, double step) {
    const Sweep sweep = makeSweep(body, pose);
    const double maxSpeed = (-sweep.centerDelta.y + sweep.angle * sweep.radius) / step;
    if (maxSpeed < MinImpactSpeed || 0.5 * body.mass * maxSpeed * maxSpeed < MinImpactEnergy)
        return std::nullopt;

    const double pad = sagitta(sweep.radius, sweep.angle);
    Position sweepLo{}, sweepHi{};
    for (size_t axis = 0; axis < 3; ++axis) {
        sweepLo[axis] = std::min(body.prevLo[axis], lo[axis]) - pad;
        sweepHi[axis] = std::max(body.prevHi[axis], hi[axis]) + pad;
    }
    std::optional<TimedHit> best;
    findVoxelSplash(game, body, sweep, sweepLo, sweepHi, step, best);

    // The spherical field is approximated by a single column at the midpoint of the sweep.
    const bool hasOcean = planet::planetMeta(game.nature.sphere.planet).hasOcean;
    const double fall = body.prevLo[1] - lo[1];
    const double speed = fall / step;
    const double energy = 0.5 * body.mass * speed * speed;
    if (hasOcean && speed >= MinImpactSpeed && energy >= MinImpactEnergy) {
        const Vec3 mid = sweep.center(0.5);
        const auto water = footingAt(game, {mid.x, lo[1], mid.z}).water;
        if (water && body.prevLo[1] > *water && lo[1] <= *water) {
            const double t = (body.prevLo[1] - *water) / fall;
            if (!best || t < best->fraction) best = TimedHit{t, {{mid.x, *water, mid.z}, energy}};
        }
    }
    return best ? std::optional{best->splash} : std::nullopt;
}

} // namespace derivean
