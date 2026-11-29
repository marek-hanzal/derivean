// Cohesive real-time game loop & floating-origin ENU world session coordinator (~898 lines).
#include "game/fn/GameWater.hpp"
#include "game/fn/TeleportAim.hpp"
#include "game/type/Game.hpp"
#include "game/type/Player.hpp"
#include "game/type/TerrainEdits.hpp"
#include "game/type/WorldProjection.hpp"
#include "water/fn/CoastalWaves.hpp"
#include "water/fn/Waves.hpp"
#include "water/type/WaterTransfer.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace derivean {
namespace {

constexpr double FixedStep = 1.0 / 120.0;
constexpr double RecenterThreshold = 98304.0;   // m horizontal offset (~0.88° arc) before floating-origin ENU anchor shifts
// Cosine of ~110 km arc on Earth (cos(110000 / 6371000) ≈ 0.999851): bounds local ENU projection of ECEF persistent state.
constexpr double LocalProjectionCos = 0.99985;

bool withinLocalProjection(const sim::TangentAnchor& anchor, sim::Vec3 ecef) {
    const double r = sim::length(ecef);
    if (r < 1e-6) return false;
    return sim::dot(ecef * (1.0 / r), anchor.up) >= LocalProjectionCos;
}

sim::Vec3 rotateByQuat(Rotation q, sim::Vec3 v) {
    const sim::Vec3 u{double(q[0]), double(q[1]), double(q[2])};
    const sim::Vec3 t = sim::cross(u, v) * 2.0;
    return v + t * double(q[3]) + sim::cross(u, t);
}

Rotation basisToQuat(sim::Vec3 ax, sim::Vec3 ay, sim::Vec3 az) {
    const double m00 = ax.x, m01 = ay.x, m02 = az.x;
    const double m10 = ax.y, m11 = ay.y, m12 = az.y;
    const double m20 = ax.z, m21 = ay.z, m22 = az.z;
    const double tr = m00 + m11 + m22;
    double x{}, y{}, z{}, w{};
    if (tr > 0.0) {
        const double s = 2.0 * std::sqrt(tr + 1.0);
        w = 0.25 * s;
        x = (m21 - m12) / s;
        y = (m02 - m20) / s;
        z = (m10 - m01) / s;
    } else if (m00 > m11 && m00 > m22) {
        const double s = 2.0 * std::sqrt(std::max(1e-12, 1.0 + m00 - m11 - m22));
        w = (m21 - m12) / s;
        x = 0.25 * s;
        y = (m01 + m10) / s;
        z = (m02 + m20) / s;
    } else if (m11 > m22) {
        const double s = 2.0 * std::sqrt(std::max(1e-12, 1.0 + m11 - m00 - m22));
        w = (m02 - m20) / s;
        x = (m01 + m10) / s;
        y = 0.25 * s;
        z = (m12 + m21) / s;
    } else {
        const double s = 2.0 * std::sqrt(std::max(1e-12, 1.0 + m22 - m00 - m11));
        w = (m10 - m01) / s;
        x = (m02 + m20) / s;
        y = (m12 + m21) / s;
        z = 0.25 * s;
    }
    const double len = std::sqrt(x * x + y * y + z * z + w * w);
    if (len < 1e-12) return {0.0f, 0.0f, 0.0f, 1.0f};
    return {float(x / len), float(y / len), float(z / len), float(w / len)};
}

// Exact continuous 15-axis Dynamic Separating Axis Test (Ericson 2004, §4.4.1 & §5.5.8) between a rotated
// voxel cube translating linearly from `p0` to `p1` (orthonormal axes `u`, uniform half-extent `h`) and a
// stationary axis-aligned wet water box (`ac`, `ae`) over `t in [0, 1]`. Returns entry `tEnter` when hit (DREV-051).
std::optional<double> sweptObbIntersectsAabb(sim::Vec3 p0, sim::Vec3 p1, const std::array<sim::Vec3, 3>& u, double h,
                                             sim::Vec3 ac, sim::Vec3 ae) {
    const sim::Vec3 t0 = p0 - ac;
    const sim::Vec3 d = p1 - p0;
    double tEnter = 0.0;
    double tExit = 1.0;

    const auto clipAxis = [&](sim::Vec3 axis, double ra, double rb) -> bool {
        const double rSum = ra + rb;
        const double s0 = sim::dot(t0, axis);
        const double ds = sim::dot(d, axis);
        if (std::abs(ds) < 1e-12) return std::abs(s0) <= rSum;
        double loT = (-rSum - s0) / ds;
        double hiT = (rSum - s0) / ds;
        if (loT > hiT) std::swap(loT, hiT);
        tEnter = std::max(tEnter, loT);
        tExit = std::min(tExit, hiT);
        return tEnter <= tExit;
    };

    constexpr sim::Vec3 eAxes[3]{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    const double aeArr[3]{ae.x, ae.y, ae.z};
    const double uArr[3][3]{
        {u[0].x, u[0].y, u[0].z},
        {u[1].x, u[1].y, u[1].z},
        {u[2].x, u[2].y, u[2].z},
    };
    // 3 world axes.
    for (int i = 0; i < 3; ++i) {
        const double rb = h * (std::abs(uArr[0][i]) + std::abs(uArr[1][i]) + std::abs(uArr[2][i]));
        if (!clipAxis(eAxes[i], aeArr[i], rb)) return std::nullopt;
    }
    // 3 OBB face axes.
    for (int k = 0; k < 3; ++k) {
        const double ra = ae.x * std::abs(u[k].x) + ae.y * std::abs(u[k].y) + ae.z * std::abs(u[k].z);
        if (!clipAxis(u[k], ra, h)) return std::nullopt;
    }
    // 9 edge cross-product axes (e_i x u_k).
    for (int i = 0; i < 3; ++i) {
        for (int k = 0; k < 3; ++k) {
            const sim::Vec3 axis = sim::cross(eAxes[i], u[k]);
            if (sim::dot(axis, axis) < 1e-12) continue;
            const double ra = ae.x * std::abs(axis.x) + ae.y * std::abs(axis.y) + ae.z * std::abs(axis.z);
            const double rb = h * (std::abs(sim::dot(axis, u[0])) + std::abs(sim::dot(axis, u[1])) + std::abs(sim::dot(axis, u[2])));
            if (!clipAxis(axis, ra, rb)) return std::nullopt;
        }
    }
    if (tEnter <= tExit && tExit >= 0.0 && tEnter <= 1.0) return tEnter;
    return std::nullopt;
}

// Resolves the actual local liquid surface elevation (m) crossed by a falling rigid body during this substep:
// - O(1) fast-out in dry air (1 macro terrain check + swept water chunk culling; ~0.02 ms even for 16x16 m slabs).
// - Inverted wet-cell -> body-local exact continuous 15-axis Dynamic OBB-vs-AABB SAT over `t in (0, 1]` catches
//   partial horizontal overlaps, pitched bottom/wing contacts, and fast diagonal passes while rejecting empty AABB
//   corners and already-submerged cells (DREV-051).
struct SplashHit {
    Position contact;
};

std::optional<SplashHit> findLocalSplashHit(const Game& game, const DebrisBody& body,
                                            const Pose& prevPose, const Pose& pose,
                                            Position sweepLo, Position sweepHi,
                                            double prevBottom, double bottom, bool hasOcean) {
    const Bounds b = body.piece.voxels.bounds;
    const Cell sz = b.size();
    if (sz.x <= 0 || sz.y <= 0 || sz.z <= 0) return std::nullopt;

    std::optional<SplashHit> best;

    // 1. Local voxel water: iterate ONLY over wet bricks & cells inside the body's 3D swept AABB (0 work in dry air!).
    if (!game.water.chunks.empty()) {
        const Cell cMin = chunkOf(cellAt({sweepLo[0], sweepLo[1] - double(VoxelSize), sweepLo[2]}));
        const Cell cMax = chunkOf(cellAt({sweepHi[0], sweepHi[1] + double(VoxelSize), sweepHi[2]}));
        bool anyWaterChunk = false;
        for (int cy = cMin.y; cy <= cMax.y && !anyWaterChunk; ++cy)
            for (int cz = cMin.z; cz <= cMax.z && !anyWaterChunk; ++cz)
                for (int cx = cMin.x; cx <= cMax.x && !anyWaterChunk; ++cx)
                    anyWaterChunk = game.water.chunks.contains({cx, cy, cz});

        if (anyWaterChunk) {
            const sim::Vec3 prevOrigin{prevPose.position[0], prevPose.position[1], prevPose.position[2]};
            const sim::Vec3 origin{pose.position[0], pose.position[1], pose.position[2]};
            const std::array<sim::Vec3, 3> prevAxes{
                rotateByQuat(prevPose.rotation, {1.0, 0.0, 0.0}),
                rotateByQuat(prevPose.rotation, {0.0, 1.0, 0.0}),
                rotateByQuat(prevPose.rotation, {0.0, 0.0, 1.0}),
            };
            const std::array<sim::Vec3, 3> axes{
                rotateByQuat(pose.rotation, {1.0, 0.0, 0.0}),
                rotateByQuat(pose.rotation, {0.0, 1.0, 0.0}),
                rotateByQuat(pose.rotation, {0.0, 0.0, 1.0}),
            };
            const Rotation prevInvRot{-prevPose.rotation[0], -prevPose.rotation[1], -prevPose.rotation[2], prevPose.rotation[3]};
            const Rotation invRot{-pose.rotation[0], -pose.rotation[1], -pose.rotation[2], pose.rotation[3]};
            const double halfVox = 0.5 * double(VoxelSize);
            const double prevHalfWorldY = halfVox * (std::abs(prevAxes[0].y) + std::abs(prevAxes[1].y) + std::abs(prevAxes[2].y));
            const double halfWorldY = halfVox * (std::abs(axes[0].y) + std::abs(axes[1].y) + std::abs(axes[2].y));

            const Cell wMin = cellAt({sweepLo[0], sweepLo[1] - double(VoxelSize), sweepLo[2]});
            const Cell wMax = cellAt({sweepHi[0], sweepHi[1] + double(VoxelSize), sweepHi[2]});
            const Cell tMin = tileOf(wMin), tMax = tileOf(wMax);

            for (int ty = tMin.y; ty <= tMax.y; ++ty) {
                for (int tz = tMin.z; tz <= tMax.z; ++tz) {
                    for (int tx = tMin.x; tx <= tMax.x; ++tx) {
                        const auto bit = game.water.bricks.find({tx, ty, tz});
                        if (bit == game.water.bricks.end() || bit->second.wet <= 0) continue;
                        const WaterBrick& brick = bit->second;
                        const int baseX = tx * VoxelsPerMeter;
                        const int baseY = ty * VoxelsPerMeter;
                        const int baseZ = tz * VoxelsPerMeter;
                        const int x0 = std::max(0, wMin.x - baseX), x1 = std::min(VoxelsPerMeter - 1, wMax.x - baseX);
                        const int y0 = std::max(0, wMin.y - baseY), y1 = std::min(VoxelsPerMeter - 1, wMax.y - baseY);
                        const int z0 = std::max(0, wMin.z - baseZ), z1 = std::min(VoxelsPerMeter - 1, wMax.z - baseZ);
                        for (int ly = y0; ly <= y1; ++ly) {
                            const int wy = baseY + ly;
                            for (int lz = z0; lz <= z1; ++lz) {
                                const int wz = baseZ + lz;
                                for (int lx = x0; lx <= x1; ++lx) {
                                    const int amt = int(brick.amount[size_t((ly * VoxelsPerMeter + lz) * VoxelsPerMeter + lx)]);
                                    if (amt <= 0) continue;
                                    const int wx = baseX + lx;
                                    const double cellBottomY = double(wy) * double(VoxelSize);
                                    const double surfaceY = cellBottomY + (double(amt) / double(WaterUnits)) * double(VoxelSize);
                                    if (surfaceY < sweepLo[1] - 1e-6 || cellBottomY > sweepHi[1] + 1e-6) continue;
                                    if (best && surfaceY <= best->contact[1]) continue;

                                    const double xMinW = double(wx) * double(VoxelSize);
                                    const double xMaxW = xMinW + double(VoxelSize);
                                    const double zMinW = double(wz) * double(VoxelSize);
                                    const double zMaxW = zMinW + double(VoxelSize);
                                    const sim::Vec3 wCenter{0.5 * (xMinW + xMaxW), 0.5 * (cellBottomY + surfaceY), 0.5 * (zMinW + zMaxW)};
                                    const sim::Vec3 wHalf{halfVox, 0.5 * (surfaceY - cellBottomY), halfVox};

                                    // Transform wet-cell AABB corners into body-local voxel space at BOTH `prevPose` and
                                    // `pose` so every solid voxel whose swept path intersects the wet cell is covered.
                                    double lMinX = 1e9, lMaxX = -1e9, lMinY = 1e9, lMaxY = -1e9, lMinZ = 1e9, lMaxZ = -1e9;
                                    for (int c = 0; c < 8; ++c) {
                                        const sim::Vec3 corner{
                                            (c & 1) ? xMaxW : xMinW,
                                            (c & 2) ? surfaceY : cellBottomY,
                                            (c & 4) ? zMaxW : zMinW,
                                        };
                                        const sim::Vec3 lp0 = rotateByQuat(prevInvRot, corner - prevOrigin) * (1.0 / double(VoxelSize));
                                        const sim::Vec3 lp1 = rotateByQuat(invRot, corner - origin) * (1.0 / double(VoxelSize));
                                        lMinX = std::min({lMinX, lp0.x, lp1.x}); lMaxX = std::max({lMaxX, lp0.x, lp1.x});
                                        lMinY = std::min({lMinY, lp0.y, lp1.y}); lMaxY = std::max({lMaxY, lp0.y, lp1.y});
                                        lMinZ = std::min({lMinZ, lp0.z, lp1.z}); lMaxZ = std::max({lMaxZ, lp0.z, lp1.z});
                                    }
                                    const int bx0 = std::max(b.min.x, b.min.x + int(std::floor(lMinX)));
                                    const int bx1 = std::min(b.max.x - 1, b.min.x + int(std::floor(lMaxX)));
                                    const int by0 = std::max(b.min.y, b.min.y + int(std::floor(lMinY)));
                                    const int by1 = std::min(b.max.y - 1, b.min.y + int(std::floor(lMaxY)));
                                    const int bz0 = std::max(b.min.z, b.min.z + int(std::floor(lMinZ)));
                                    const int bz1 = std::min(b.max.z - 1, b.min.z + int(std::floor(lMaxZ)));
                                    if (bx0 > bx1 || by0 > by1 || bz0 > bz1) continue;

                                    bool hitThisCell = false;
                                    for (int by = by0; by <= by1 && !hitThisCell; ++by) {
                                        for (int bz = bz0; bz <= bz1 && !hitThisCell; ++bz) {
                                            for (int bx = bx0; bx <= bx1 && !hitThisCell; ++bx) {
                                                if (body.piece.voxels[{bx, by, bz}] == Material::Air) continue;
                                                const double lx = (double(bx - b.min.x) + 0.5) * double(VoxelSize);
                                                const double ly = (double(by - b.min.y) + 0.5) * double(VoxelSize);
                                                const double lz = (double(bz - b.min.z) + 0.5) * double(VoxelSize);
                                                const sim::Vec3 p0 = prevOrigin + prevAxes[0] * lx + prevAxes[1] * ly + prevAxes[2] * lz;
                                                const sim::Vec3 p1 = origin + axes[0] * lx + axes[1] * ly + axes[2] * lz;
                                                if (p1.y >= p0.y) continue;
                                                if (p1.y - halfWorldY > surfaceY || p0.y - prevHalfWorldY <= cellBottomY) continue;
                                                const auto hitT = sweptObbIntersectsAabb(p0, p1, axes, halfVox, wCenter, wHalf);
                                                // Require fresh entry during (0, 1] (or crossing from above surfaceY) so
                                                // already-submerged voxels never fire spurious splashes.
                                                if (hitT && (*hitT > 1e-9 || p0.y - prevHalfWorldY > surfaceY)) {
                                                    best = SplashHit{{wCenter.x, surfaceY, wCenter.z}};
                                                    hitThisCell = true;
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // 2. Macro ocean waves / inland freshwater lakes: ONE terrain query at body center (O(1) cost!).
    const double cx = 0.5 * (sweepLo[0] + sweepHi[0]);
    const double cz = 0.5 * (sweepLo[2] + sweepHi[2]);
    const sim::Vec3 uBody = sim::normalized(sim::localToEcef(game.anchor, cx, bottom, cz));
    const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(game.nature.sphere.planet, uBody);
    std::optional<double> macroSurface;
    if (hasOcean && col.oceanConnected) {
        const double baseSea = game.waves.seaLevel + game.waves.tideHeight;
        const double bedDepth = std::max(0.05, baseSea - col.ground);
        const double waveSurface = game.waves.seaLevel + sim::sampleWaveField(game.waves, cx, cz, bedDepth, true).height;
        if (waveSurface > col.ground + 0.02) macroSurface = waveSurface;
    } else if (col.freshwaterLevel > col.ground + 0.02) {
        macroSurface = col.freshwaterLevel;
    }
    if (macroSurface && prevBottom > *macroSurface && bottom <= *macroSurface) {
        if (!best || *macroSurface > best->contact[1]) {
            best = SplashHit{{cx, *macroSurface, cz}};
        }
    }
    return best;
}

// Authoritative solid check during `reanchorLoadedFrame` (when chunks are unloaded): inspects explicit edits first,
// then falls back to natural generated sphere terrain so restored water never overlaps natural moss/rock (DREV-012).
bool isSolidAfterReanchor(const Game& game, const sim::TangentAnchor& anchor, Cell point) {
    const Cell chunk = chunkOf(point);
    if (const auto it = game.edits.chunks.find(chunk); it != game.edits.chunks.end() && it->second) {
        const Cell local = point - chunk * ChunkSide;
        const uint8_t raw = (*it->second)[size_t((local.y * ChunkSide + local.z) * ChunkSide + local.x)];
        if (raw != Untouched) {
            const Material m = static_cast<Material>(raw);
            return m != Material::Air && materialInfo(m).matter != Matter::Liquid;
        }
    }
    // Match `sampleSphereBlock` exact `(u, alt = ly)` projection so natural-terrain check agrees voxel-for-voxel
    // with streamed columns at all distances from the anchor (DREV-012).
    const double lx = (double(point.x) + 0.5) * double(VoxelSize);
    const double ly = (double(point.y) + 0.5) * double(VoxelSize);
    const double lz = (double(point.z) + 0.5) * double(VoxelSize);
    const sim::Vec3 u = sim::normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
    const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(game.nature.sphere.planet, u);
    const Material m = sim::sphereSolidAt(game.nature.sphere.planet, col, u, ly);
    return m != Material::Air && materialInfo(m).matter != Matter::Liquid;
}

void projectEditIntoLocal(Game& game, Cell point, Material material) {
    const Cell chunk = chunkOf(point);
    auto& edits = game.edits.chunks[chunk];
    if (!edits) {
        edits = std::make_unique<ChunkEdits>();
        edits->fill(Untouched);
        game.edits.levels[{chunk.x, 0, chunk.z}].push_back(chunk.y);
    }
    const Cell local = point - chunk * ChunkSide;
    (*edits)[size_t((local.y * ChunkSide + local.z) * ChunkSide + local.x)] = uint8_t(material);
    game.editedTiles.insert(tileOf(point));
}

using Clock = std::chrono::steady_clock;

double millisecondsSince(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

void retireDebris(Game& game, Frame& frame) {
    const double playerY = game.physics.feet()[1] + 0.035;
    std::erase_if(game.bodies, [&](const DebrisBody& body) {
        const double top = game.physics.verticalExtent(body.id).second;
        if (!inVoid(game.world, top) || top >= playerY) return false;
        frame.retired.push_back(body.id.GetIndexAndSequenceNumber());
        game.physics.removeBody(body.id);
        game.debrisEscapedKg += body.mass;
        return true;
    });
}

void suspendStrays(Game& game) {
    for (DebrisBody& body : game.bodies) {
        const auto [low, high] = game.physics.extent(body.id);
        const Cell first = chunkOf(cellAt(low)), last = chunkOf(cellAt(high));
        bool stray = false;
        for (int y = first.y; y <= last.y && !stray; ++y)
            for (int z = first.z; z <= last.z && !stray; ++z)
                for (int x = first.x; x <= last.x && !stray; ++x) stray = !known(game.world, {x, y, z});
        if (stray == body.suspended) continue;
        body.suspended = stray;
        game.physics.suspend(body.id, stray);
    }
}

void move(Game& game, const Command& command, double scale, const Footing& footing) {
    streamColliders(game);
    // Keep stray suspension coupled to every 120 Hz substep so chunk-boundary behavior never depends on batching (DREV-040).
    suspendStrays(game);
    game.physics.movePlayer(float(FixedStep), playerMove(game, command, scale, footing));
    suspendStrays(game);
    game.jumpQueued = false;

    double lowestMoving = game.physics.feet()[1] + 0.035;
    const bool hasOcean = game.nature.sphere.planet.surfaceWater > 0.0 && game.waves.seaLevel > -50000.0;
    for (auto& body : game.bodies) {
        const auto [lo, hi] = game.physics.extent(body.id);
        const Pose bodyPose = game.physics.pose(body.id);
        const double bottom = lo[1];
        lowestMoving = std::min(lowestMoving, bottom);
        const double prevBottom = body.prevBottom;
        const Pose prevPose = body.prevPose;
        const Position prevLo = body.prevLo;
        const Position prevHi = body.prevHi;
        const bool hadPrev = body.hasPrevBottom;
        body.prevBottom = bottom;
        body.prevPose = bodyPose;
        body.prevLo = lo;
        body.prevHi = hi;
        body.hasPrevBottom = true;
        if (body.suspended || !hadPrev) continue;
        // Require actual downward crossing of the true local water surface anywhere across the body's 3D swept
        // trajectory (voxel pools, ocean waves, and freshwater lakes; catches edge, wing & diagonal hits; DREV-051).
        const double impactSpeed = (prevBottom - bottom) / FixedStep;
        if (impactSpeed < 0.5) continue;
        const uint32_t bodyKey = body.id.GetIndexAndSequenceNumber();
        const double energy = 0.5 * double(body.mass) * impactSpeed * impactSpeed;
        if (energy < 20.0 || game.splashedBodies.contains(bodyKey)) continue;
        const Position sweepLo{std::min(prevLo[0], lo[0]), std::min(prevLo[1], lo[1]), std::min(prevLo[2], lo[2])};
        const Position sweepHi{std::max(prevHi[0], hi[0]), std::max(prevHi[1], hi[1]), std::max(prevHi[2], hi[2])};
        const std::optional<SplashHit> hit =
            findLocalSplashHit(game, body, prevPose, bodyPose, sweepLo, sweepHi, prevBottom, bottom, hasOcean);
        if (!hit) continue;
        const Position& pos = hit->contact;
        if (game.splashedBodies.insert(bodyKey).second) {
            emitWaveImpulse(game, pos, energy, sim::WaveImpulseKind::Splash);
            for (int f = 0; f < 10 && game.water.foam.size() < 384; ++f) {
                const double ang = double(f) * 0.62831853;
                const double spd = 1.1 + 0.35 * double(f % 3);
                game.water.foam.push_back({
                    {pos[0] + std::cos(ang) * 0.2, pos[1] + 0.08, pos[2] + std::sin(ang) * 0.2},
                    {std::cos(ang) * spd, 1.3 + 0.25 * double(f % 4), std::sin(ang) * spd},
                    float(0.028 + 0.008 * double(f % 4)),
                    0.55,
                    0.55,
                });
            }
        }
    }
    advanceWater(game.water, game.world, FixedStep, &game.physics, lowestMoving, game.waterEnv);
    if (hasOcean && game.water.ticks != game.lastCoastalTick) {
        game.lastCoastalTick = game.water.ticks;
        stepCoastalWaves(game.water, game.world, game.waves, game.physics.eye(), game.coastalCursor,
                         &game.nature.sphere.planet, &game.anchor, &game.waterFlow);
    }
    stepSand(game.sand, game.world, game.water, FixedStep, game.landed, &game.physics, lowestMoving);
    if (!game.landed.empty()) {
        markTerrainChanged(game, game.landed);
        game.landed.clear();
    }
    game.accumulator -= FixedStep;
    game.clock += FixedStep;
    game.waves.time = game.clock;
}

// Rebuilds transient anchor-local chunk/collider/mesh caches after an ENU anchor shift while preserving all
// persistent world-space state (voxel edits, TakeEdits journal, water, sand, debris, and wave impulses; DREV-012).
void reanchorLoadedFrame(Game& game, const sim::TangentAnchor& prevAnchor, Frame& frame) {
    const sim::TangentAnchor& nextAnchor = game.anchor;
    resetStream(game.stream, game.world, game.anchorEpoch);
    for (Cell key : game.visible) frame.unloaded.push_back(key);
    for (Cell key : game.view.water)
        frame.waterMeshes.push_back({key, {key.x * ChunkMeters, key.y * ChunkMeters, key.z * ChunkMeters}, {}});
    game.visible.clear();
    game.dirtyTerrain.clear();
    game.dirtyColliders.clear();
    game.editedTiles.clear();

    // 1. Preserve edits.log verbatim and reproject nearby ECEF voxel overrides in chronological seq order,
    //    tracking each local cell's projected ECEF keys so later edits cleanly supersede them (DREV-012).
    std::vector<Edit> savedLog = std::move(game.edits.log);
    game.edits = EditStore{};
    game.edits.log = std::move(savedLog);
    game.localEditKeys.clear();
    std::vector<std::pair<EcefVoxelKey, const WorldVoxelEdit*>> nearbyEdits;
    for (const auto& [key, edit] : game.worldEdits) {
        if (withinLocalProjection(nextAnchor, edit.ecef)) nearbyEdits.emplace_back(key, &edit);
    }
    std::sort(nearbyEdits.begin(), nearbyEdits.end(), [](const auto& a, const auto& b) {
        return a.second->seq < b.second->seq;
    });
    for (const auto& [key, edit] : nearbyEdits) {
        const sim::Vec3 local = sim::ecefToLocal(nextAnchor, edit->ecef);
        const Cell target = cellAt({local.x, local.y, local.z});
        projectEditIntoLocal(game, target, edit->material);
        game.localEditKeys[target].push_back(key);
    }

    // 2. Stash active local water cells & parcels in ECEF (reusing exact original ECEF sub-records from
    //    `water.origins` whenever a cell has not been mutated by `addWater`, preserving coalesced 80+100 cells
    //    while invalidating drained/refilled 180->0->180 cells; DREV-012).
    WaterBudget savedWaterBudget = game.water.budget;
    uint64_t stashedNow = 0;
    forEachWater(game.water, [&](Cell point, int amount) {
        if (const auto orig = game.water.origins.find(point); orig != game.water.origins.end()) {
            int sum = 0;
            for (const WaterOrigin& rec : orig->second) sum += rec.amount;
            if (sum == amount) {
                for (const WaterOrigin& rec : orig->second) {
                    game.stashedWater.push_back({{rec.ecef[0], rec.ecef[1], rec.ecef[2]}, rec.amount});
                    stashedNow += uint64_t(rec.amount);
                }
                return;
            }
        }
        const sim::Vec3 ecef = sim::localToEcef(
            prevAnchor,
            (point.x + 0.5) * double(VoxelSize),
            (point.y + 0.5) * double(VoxelSize),
            (point.z + 0.5) * double(VoxelSize));
        game.stashedWater.push_back({ecef, amount});
        stashedNow += uint64_t(amount);
    });
    for (const WaterParcel& p : game.water.parcels) {
        game.stashedParcels.push_back({
            sim::localToEcef(prevAnchor, p.position[0], p.position[1], p.position[2]),
            sim::localVectorToEcef(prevAnchor, {p.velocity[0], p.velocity[1], p.velocity[2]}),
            p.amount,
        });
        stashedNow += uint64_t(p.amount);
    }
    savedWaterBudget.stashed += stashedNow;
    savedWaterBudget.bulk = 0;
    savedWaterBudget.airborne = 0;
    game.water = WaterState{};
    game.water.budget = savedWaterBudget;
    game.lastWaterProjection = 0;
    game.lastCoastalTick = 0;
    std::erase_if(game.stashedWater, [&](StashedWaterCell& w) {
        if (!withinLocalProjection(nextAnchor, w.ecef)) return false;
        const sim::Vec3 local = sim::ecefToLocal(nextAnchor, w.ecef);
        const Cell base = cellAt({local.x, local.y, local.z});
        // Place only up to each non-solid cell's remaining `WaterUnits` room (checking BOTH explicit edits AND
        // natural generated sphere terrain so water never coexists with solid moss/rock; DREV-012).
        constexpr std::array<Cell, 7> TryOrder{{{0, 0, 0}, {0, 1, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}, {0, -1, 0}}};
        for (Cell d : TryOrder) {
            if (w.amount <= 0) break;
            const Cell cand = base + d;
            if (isSolidAfterReanchor(game, nextAnchor, cand)) continue;
            const int room = WaterUnits - waterAt(game.water, cand);
            if (room <= 0) continue;
            const int put = std::min(w.amount, room);
            const int placed = restoreWater(game.water, cand, put);
            if (placed > 0) {
                game.water.origins[cand].push_back({{w.ecef.x, w.ecef.y, w.ecef.z}, placed});
                game.water.budget.stashed -= uint64_t(placed);
                w.amount -= placed;
            }
        }
        return w.amount <= 0;
    });
    std::erase_if(game.stashedParcels, [&](const StashedWaterParcel& p) {
        if (!withinLocalProjection(nextAnchor, p.ecefPos)) return false;
        const sim::Vec3 lp = sim::ecefToLocal(nextAnchor, p.ecefPos);
        const sim::Vec3 lv = sim::ecefVectorToLocal(nextAnchor, p.ecefVel);
        game.water.parcels.push_back({{lp.x, lp.y, lp.z}, {lv.x, lv.y, lv.z}, p.amount});
        game.water.budget.airborne += uint64_t(p.amount);
        game.water.budget.stashed -= uint64_t(p.amount);
        return true;
    });

    // 3. Transform wave impulse origins into the new local frame.
    std::erase_if(game.waveImpulses, [&](sim::WaveImpulse& imp) {
        const sim::Vec3 ecef = sim::localToEcef(prevAnchor, imp.origin.x, imp.origin.y, imp.origin.z);
        if (!withinLocalProjection(nextAnchor, ecef)) return true;
        imp.origin = sim::ecefToLocal(nextAnchor, ecef);
        return false;
    });
    game.splashedBodies.clear();

    // 4. Stash sand grains in ECEF, preserve deposited/escaped counters, and restore nearby grains.
    const uint64_t savedSandDeposited = game.sand.deposited;
    const uint64_t savedSandEscaped = game.sand.escaped;
    for (const SandGrain& g : game.sand.grains) {
        game.stashedSand.push_back({
            sim::localToEcef(prevAnchor, g.position[0], g.position[1], g.position[2]),
            sim::localVectorToEcef(prevAnchor, {g.velocity[0], g.velocity[1], g.velocity[2]}),
            g.material,
        });
    }
    game.sand = SandState{};
    game.sand.deposited = savedSandDeposited;
    game.sand.escaped = savedSandEscaped;
    std::erase_if(game.stashedSand, [&](const StashedSandGrain& g) {
        if (!withinLocalProjection(nextAnchor, g.ecefPos)) return false;
        const sim::Vec3 lp = sim::ecefToLocal(nextAnchor, g.ecefPos);
        const sim::Vec3 lv = sim::ecefVectorToLocal(nextAnchor, g.ecefVel);
        game.sand.grains.push_back({{lp.x, lp.y, lp.z}, {lv.x, lv.y, lv.z}, g.material});
        return true;
    });

    game.view = StreamView{};
    for (const auto& [key, body] : game.terrain) {
        if (!body.IsInvalid()) game.physics.removeBody(body);
    }
    game.terrain.clear();
    game.colliders.pending.clear();
    game.colliders.stale = true;
    game.colliderCenters.clear();

    // 5. Stash active debris in ECEF with exact float position, orientation & linear/angular velocity (no voxel
    //    grid snapping or zeroing of falling momentum; DREV-012), and restore nearby debris in the new ENU frame.
    for (const DebrisBody& body : game.bodies) {
        const Pose pose = game.physics.pose(body.id);
        const auto [linVel, angVel] = game.physics.bodyVelocity(body.id);
        const sim::Vec3 ecef = sim::localToEcef(prevAnchor, pose.position[0], pose.position[1], pose.position[2]);
        const sim::Vec3 ecefAxisX = sim::normalized(sim::localVectorToEcef(prevAnchor, rotateByQuat(pose.rotation, {1.0, 0.0, 0.0})));
        const sim::Vec3 ecefAxisY = sim::normalized(sim::localVectorToEcef(prevAnchor, rotateByQuat(pose.rotation, {0.0, 1.0, 0.0})));
        const sim::Vec3 ecefLin = sim::localVectorToEcef(prevAnchor, {linVel[0], linVel[1], linVel[2]});
        const sim::Vec3 ecefAng = sim::localVectorToEcef(prevAnchor, {angVel[0], angVel[1], angVel[2]});
        if (!body.piece.voxels.cells.empty()) {
            game.stashedDebris.push_back({ecef, ecefAxisX, ecefAxisY, ecefLin, ecefAng, body.piece});
        }
        frame.retired.push_back(body.id.GetIndexAndSequenceNumber());
        game.physics.removeBody(body.id);
    }
    game.bodies.clear();
    std::erase_if(game.stashedDebris, [&](const StashedDebris& d) {
        if (!withinLocalProjection(nextAnchor, d.ecefPos)) return false;
        const sim::Vec3 local = sim::ecefToLocal(nextAnchor, d.ecefPos);
        const sim::Vec3 lx = sim::normalized(sim::ecefVectorToLocal(nextAnchor, d.ecefAxisX));
        const sim::Vec3 lyRaw = sim::normalized(sim::ecefVectorToLocal(nextAnchor, d.ecefAxisY));
        const sim::Vec3 lz = sim::normalized(sim::cross(lx, lyRaw));
        const sim::Vec3 ly = sim::cross(lz, lx);
        const sim::Vec3 lv = sim::ecefVectorToLocal(nextAnchor, d.ecefLinVel);
        const sim::Vec3 av = sim::ecefVectorToLocal(nextAnchor, d.ecefAngVel);
        const Pose restoredPose{{local.x, local.y, local.z}, basisToQuat(lx, ly, lz)};
        spawnDebrisPiece(game, frame, d.piece, restoredPose, {lv.x, lv.y, lv.z}, {av.x, av.y, av.z});
        return true;
    });
    game.latestClouds.reset();
    game.mesoValid = false;
    resetCubes(game.cubes, game.anchorEpoch, frame.cubes);
}

void ensurePlayableFloor(VoxelWorld& world, double surfaceY) {
    if (surfaceY < double(world.voidLevel) * ChunkMeters + 256.0) {
        world.voidLevel = std::min(world.voidLevel, int(std::floor((surfaceY - 512.0) / ChunkMeters)));
    }
}

// Re-anchors the local ENU tangent frame under the player when horizontal distance exceeds RecenterThreshold,
// enabling seamless right-angle 0.25 m voxel travel anywhere across the entire 40,030 km sphere.
bool maybeRecenter(Game& game, Frame& frame) {
    const Position feet = game.physics.feet();
    if (std::hypot(feet[0], feet[2]) <= RecenterThreshold) return false;

    const sim::TangentAnchor prevAnchor = game.anchor;
    flushEdits(game);
    const sim::Vec3 ecefFeet = sim::localToEcef(prevAnchor, feet[0], feet[1], feet[2]);
    // Parallel-transport the local tangent basis smoothly across poles with zero 90° yaw jump (DREV-034).
    const sim::TangentAnchor next = sim::transportAnchor(prevAnchor, sim::normalized(ecefFeet));
    const sim::Vec3 localFeet = sim::ecefToLocal(next, ecefFeet);

    ensurePlayableFloor(game.world, localFeet.y);
    game.anchor = next;
    ++game.anchorEpoch;
    game.physics.returnPlayer({localFeet.x, localFeet.y, localFeet.z});
    game.spawn = {0.0, localFeet.y, 0.0};
    reanchorLoadedFrame(game, prevAnchor, frame);
    return true;
}

Bounds particleView(Position eye) {
    const Cell center = chunkOf(cellAt(eye));
    const Cell spread{Visibility, Visibility, Visibility};
    return {chunkBounds(center - spread).min, chunkBounds(center + spread).max};
}

void streamTerrain(Game& game, Frame& frame, bool moved) {
    const auto start = Clock::now();
    const Position feet = game.physics.feet(), velocity = game.physics.velocity();
    advanceStream(game.stream, game.nature, game.anchor, game.anchorEpoch, game.world, game.edits,
                  feet, std::hypot(velocity[0], velocity[1], velocity[2]));
    const bool changed = !game.stream.loaded.empty() || !game.stream.dropped.empty();
    if (changed) game.colliders.stale = true;
    // Displace any restored water cell that ended up overlapping a newly materialized natural solid voxel (DREV-012).
    if (!game.stream.loaded.empty() && !game.water.chunks.empty()) {
        for (const LoadedChunk& lc : game.stream.loaded) {
            if (!lc.occupied || !game.water.chunks.contains(lc.key)) continue;
            const Cell tOrigin = lc.key * TerrainChunk::TileSide;
            for (int ty = 0; ty < TerrainChunk::TileSide; ++ty)
                for (int tz = 0; tz < TerrainChunk::TileSide; ++tz)
                    for (int tx = 0; tx < TerrainChunk::TileSide; ++tx) {
                        const Cell tile = tOrigin + Cell{tx, ty, tz};
                        const auto bit = game.water.bricks.find(tile);
                        if (bit == game.water.bricks.end() || bit->second.wet <= 0) continue;
                        std::vector<Cell> overlapped;
                        const Cell cellOrigin = tile * VoxelsPerMeter;
                        for (int i = 0; i < TerrainTile::CellCount; ++i) {
                            if (bit->second.amount[size_t(i)] == 0) continue;
                            const Cell p = cellOrigin + Cell{i % VoxelsPerMeter, i / (VoxelsPerMeter * VoxelsPerMeter), i / VoxelsPerMeter % VoxelsPerMeter};
                            if (materialAt(game.world, p) != Material::Air) overlapped.push_back(p);
                        }
                        for (Cell p : overlapped) {
                            // Displace strictly through connected open air (`displaceWater`). Never jump through a
                            // solid barrier/roof; if completely trapped in solid rock, infiltrate into pores cleanly
                            // so zero water coexists with solid voxels and the budget ledger remains closed (DREV-012).
                            if (displaceWater(game.water, game.world, p)) continue;
                            const int held = waterAt(game.water, p);
                            if (held > 0) {
                                addWater(game.water, p, -held);
                                game.water.budget.infiltrated += uint64_t(held);
                            }
                        }
                    }
        }
    }
    suspendStrays(game);
    if (changed || moved || game.flying) resolveOverlap(game);
    frame.generationMs = game.stream.generationMs;
    frame.streamingMs += millisecondsSince(start);
}

void projectNature(Game& game, Frame& frame, bool recentered, const sim::SphereTerrainColumn* cachedColumn) {
    const auto start = Clock::now();
    projectScene(game, frame);
    const Footing footing = footingAt(game, frame.eye, cachedColumn);
    const double clearance = footing.ground ? frame.eye[1] - *footing.ground : 0.0;
    const Position velocity = game.physics.velocity();
    advanceCubes(game.cubes, game.nature, game.anchor, game.anchorEpoch, frame.eye, clearance,
                 std::hypot(velocity[0], velocity[1], velocity[2]), frame.cubes);
    for (int level = FinestCubes; level <= CoarsestCubes; ++level) {
        const CubeLevel& held = game.cubes.levels[size_t(level - FinestCubes)];
        frame.cubeLevels.push_back({level, held.wanted, held.held, held.settled, held.box});
    }
    frame.streamingMs += millisecondsSince(start);

    frame.ground = footing.ground;
    frame.playerVelocity = velocity;
    // Clear ocean waterLevel only when player is actually beneath a solid cave roof below the natural bed.
    const Position feetNow = game.physics.feet();
    const Cell underFeet = cellAt({feetNow[0], feetNow[1] - 0.18, feetNow[2]});
    const Material voxelUnder = known(game.world, chunkOf(underFeet)) ? materialAt(game.world, underFeet) : Material::Air;
    frame.groundMaterial = (voxelUnder != Material::Air)
        ? voxelUnder
        : footing.column.surface;
    frame.onGround = !game.flying && !game.held && game.physics.onGround();
    if (!recentered && frame.onGround && !game.lastOnGround && game.lastVelY < -2.2) {
        const float landEnergy = static_cast<float>(std::clamp((-game.lastVelY - 2.0) / 10.0, 0.25, 1.0));
        frame.impacts.push_back({feetNow, frame.groundMaterial, landEnergy, ImpactKind::Land});
    }
    game.lastOnGround = frame.onGround;
    game.lastVelY = velocity[1];

    const bool inRoofedCave = footing.ground && feetNow[1] <= *footing.ground - 1.0
        && materialAt(game.world, cellAt({feetNow[0], feetNow[1] + PlayerHeight + 0.25, feetNow[2]})) != Material::Air;
    frame.waterLevel = inRoofedCave ? std::nullopt : footing.water;
    frame.overOcean = !inRoofedCave && footing.overOcean;
    frame.siteReady = frame.localReady = frame.regionReady = true;
    frame.pendingChunks = game.stream.missing + game.stream.arrived.size() + game.view.queue.size();
    frame.pendingCubes = game.cubes.missing;
    frame.farReady = game.cubes.whole;
    frame.farData = game.cubes.shownByData;
    frame.streamingReady = !game.held;
    projectWaterState(game, frame);
    projectSky(game, frame, footing.ground, recentered, &footing.column);
}

void turnCalendar(Game& game, const Command& command) {
    game.calendar.seconds += std::max(0.0, command.timeJump);
    if (command.active) game.calendar.seconds += std::clamp(command.timeRate, 0.0, MaxTimeRate) * std::clamp(command.elapsed, 0.0, 0.1);
}

void recoverPlayer(Game& game) {
    const double eyeY = game.physics.eye()[1];
    bool lost = inVoid(game.world, eyeY + 2);
    for (const auto& body : game.bodies) {
        const auto [bottom, top] = game.physics.verticalExtent(body.id);
        if (!inVoid(game.world, top) && bottom < eyeY) lost = false;
    }
    if (lost) game.physics.returnPlayer(game.spawn);
}

} // namespace

Game::Game(const PlanetOptions& options)
    : nature(NatureOptions{options.seed, options.age, options.threads}), calendar{options.age, 0} {
    calendar.seconds = nature.sphere.instant.seconds;
    world.streamed.emplace();
    stream.finished = std::make_shared<Mailbox<ColumnResult>>();
    cubes.reach = std::clamp(options.cubeReach, 64, 256);
    cubes.finished = std::make_shared<Mailbox<CubeColumn>>();
    colliders.finished = std::make_shared<Mailbox<ShapeResult>>();
    cloudJobs.finished = std::make_shared<Mailbox<CloudJobResult>>();
    // Share one playable floor across spawn, column voxel streaming, void recovery, and WorldInfo:
    // keep WorldFloor (-8192 m) on mature worlds and extend smoothly when young Hadean surfaces sit deeper (DREV-036).
    const SphereStart rawStart = findSphereStart(nature.sphere, options.spawn, -1e9);
    world.voidLevel = rawStart.feet[1] < sim::WorldFloor + 256.0
        ? std::min(WorldFloorLevel, int(std::floor((rawStart.feet[1] - 512.0) / ChunkMeters)))
        : WorldFloorLevel;
    const SphereStart start = findSphereStart(nature.sphere, options.spawn, double(world.voidLevel) * ChunkMeters);
    anchor = start.anchor;
    spawn = start.feet;
    waves.seaLevel = nature.sphere.planet.seaLevel;
    physics.returnPlayer(spawn);
}

Frame advance(Game& game, const Command& command) {
    const auto start = Clock::now();
    Frame frame{};
    bool recentered = false;
    bool teleported = command.teleport.has_value();
    if (command.teleportSphere) {
        const sim::TangentAnchor prevAnchor = game.anchor;
        flushEdits(game);
        const sim::Vec3 u = sim::normalized(*command.teleportSphere);
        const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(game.nature.sphere.planet, u);
        const double surface = col.oceanConnected
            ? std::max(col.ground, col.seaLevel)
            : col.ground;
        ensurePlayableFloor(game.world, surface);
        const double feetY = surface + (game.flying ? 60.0 : 2.5);
        game.anchor = sim::anchorAt(u);
        ++game.anchorEpoch;
        game.spawn = {0.0, feetY, 0.0};
        game.physics.returnPlayer(game.spawn);
        reanchorLoadedFrame(game, prevAnchor, frame);
        recentered = true;
    } else if (command.teleport) {
        game.physics.returnPlayer(*command.teleport);
    } else if (command.active && command.teleportAim) {
        if (const auto dest = resolveAimTeleport(game, command.direction)) {
            teleported = true;
            ensurePlayableFloor(game.world, dest->localFeet[1]);
            if (dest->recenter) {
                const sim::TangentAnchor prevAnchor = game.anchor;
                flushEdits(game);
                game.anchor = sim::transportAnchor(prevAnchor, dest->sphereDir);
                ++game.anchorEpoch;
                game.spawn = dest->localFeet;
                game.physics.returnPlayer(game.spawn);
                reanchorLoadedFrame(game, prevAnchor, frame);
                recentered = true;
            } else {
                game.physics.returnPlayer(dest->localFeet);
            }
        }
    }
    frame.timeJumped = command.timeJump > 60.0;
    turnCalendar(game, command);
    const bool geologyChanged = sim::advanceSphereWorld(game.nature.sphere, game.calendar.seconds);
    if (geologyChanged) {
        const sim::TangentAnchor prevAnchor = game.anchor;
        flushEdits(game);
        game.nature.publishPlanetSnapshot();
        ++game.anchorEpoch;
        reanchorLoadedFrame(game, prevAnchor, frame);
    }
    if (command.active && command.fly) {
        game.flying = !game.flying;
        if (!game.flying) game.physics.returnPlayer(game.physics.feet());
        game.lastOnGround = true;
        game.lastVelY = 0.0;
    }
    recentered = maybeRecenter(game, frame) || recentered;
    if (teleported || recentered) {
        game.lastOnGround = true;
        game.lastVelY = 0.0;
    }
    streamTerrain(game, frame, teleported || recentered);
    streamColliders(game);
    game.held = awaitsGround(game);
    if (command.active && (command.dig || command.place)) {
        if (const auto hit = game.physics.aim(command.direction)) editTerrain(game, frame, *hit, command);
        streamColliders(game);
    }
    prepareClouds(game, frame, recentered);
    const Position footingAtPos = game.physics.feet();
    const sim::SphereTerrainColumn column = footingColumnAt(game, footingAtPos);
    prepareWater(game, frame, column);
    if (command.active) {
        game.jumpQueued |= command.jump;
        game.accumulator += std::clamp(command.elapsed, 0.0, 0.1);
        const double scale = std::max(1.0, std::hypot(double(command.x), double(command.z)));
        Position cachedPoint = footingAtPos;
        sim::SphereTerrainColumn cachedColumn = column;
        while (game.accumulator + 1e-9 >= FixedStep) {
            const Position feet = game.physics.feet();
            if (std::hypot(feet[0] - cachedPoint[0], feet[2] - cachedPoint[2]) >= 1e-4) {
                cachedColumn = footingColumnAt(game, feet);
                cachedPoint = feet;
            }
            move(game, command, scale, footingAt(game, feet, &cachedColumn));
        }
        recoverPlayer(game);
        retireDebris(game, frame);
        streamColliders(game);
        if (const auto hit = game.physics.aim(command.direction); hit && hit->terrain)
            frame.target = Target{hit->voxel, materialAt(game.world, hit->voxel)};
    } else {
        game.jumpQueued = false;
        game.accumulator = 0;
    }

    frame.eye = game.physics.eye();
    const bool reuseColumn = std::hypot(frame.eye[0] - footingAtPos[0], frame.eye[2] - footingAtPos[2]) < 1e-4;
    projectNature(game, frame, recentered, reuseColumn ? &column : nullptr);
    const Bounds view = particleView(frame.eye);
    const Cell pAnchor = chunkBounds(chunkOf(cellAt(frame.eye))).min;
    frame.particleOrigin = {pAnchor.x * double(VoxelSize), pAnchor.y * double(VoxelSize), pAnchor.z * double(VoxelSize)};
    projectWaterParticles(frame.particles, game.water, view, frame.particleOrigin);
    projectSand(frame.particles, game.sand, view, frame.particleOrigin);
    frame.water = game.water.budget;
    frame.waterDepth = waterDepth(game.water, {frame.eye[0], frame.eye[1] - (PlayerEyeHeight - 0.035), frame.eye[2]});
    frame.eyeWaterDepth = waterDepth(game.water, frame.eye);
    for (const auto& body : game.bodies)
        frame.debris.push_back({body.id.GetIndexAndSequenceNumber(), game.physics.pose(body.id)});
    frame.flying = game.flying;
    frame.editedTiles = game.editedTiles.size();
    frame.visibleChunks = game.visible.size();
    frame.bodies = game.bodies.size();
    frame.sandAirborne = game.sand.grains.size();
    frame.sandDeposited = game.sand.deposited;
    frame.sandEscaped = game.sand.escaped;
    frame.debrisEscapedKg = game.debrisEscapedKg;
    frame.excavatedKg = game.excavatedKg;
    frame.buildStock = game.buildStock;
    frame.nativeMs = millisecondsSince(start);
    return frame;
}

void emitWaveImpulse(Game& game, Position origin, double energyJoules, sim::WaveImpulseKind kind) {
    pushWaveImpulse(game.waveImpulses, origin, game.clock, energyJoules, kind);
    game.waves.impulses = game.waveImpulses;
}

std::vector<Edit> takeEdits(Game& game) { return takeEdits(game.edits); }

} // namespace derivean
