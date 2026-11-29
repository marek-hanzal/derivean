// Cohesive real-time game loop & floating-origin ENU world session coordinator (~642 lines).
#include "game/fn/TeleportAim.hpp"
#include "game/type/Game.hpp"
#include "game/type/Player.hpp"
#include "game/type/TerrainEdits.hpp"
#include "game/type/WorldProjection.hpp"
#include "water/fn/CoastalWaves.hpp"
#include "water/fn/Waves.hpp"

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

// Resolves the actual local liquid surface elevation (m) across the falling body's real solid voxels
// transformed by its live 3D Pose (voxel pools, ocean waves, and freshwater lakes): guarantees 100% hit
// coverage across every voxel of a slab AND zero false splashes from empty corners of rotated AABBs (DREV-051).
struct SplashHit {
    Position contact;
};

std::optional<SplashHit> findLocalSplashHit(const Game& game, const DebrisBody& body, const Pose& pose,
                                            double prevBottom, double bottom, bool hasOcean) {
    const double drop = std::max(0.0, prevBottom - bottom);
    const Bounds b = body.piece.voxels.bounds;
    const Cell sz = b.size();
    if (sz.x <= 0 || sz.y <= 0 || sz.z <= 0) return std::nullopt;

    std::optional<SplashHit> best;
    const auto probePoint = [&](double px, double wy, double pz) {
        const double prevY = wy + drop;
        const Cell highCell = cellAt({px, prevY, pz});
        const Cell lowCell = cellAt({px, wy, pz});
        const int yHigh = highCell.y;
        const int yLow = std::max(lowCell.y - 1, yHigh - 16);
        std::optional<double> surface;
        for (int y = yHigh; y >= yLow; --y) {
            const int amt = waterAt(game.water, {highCell.x, y, highCell.z});
            if (amt > 0) {
                surface = (double(y) + double(amt) / double(WaterUnits)) * double(VoxelSize);
                break;
            }
        }
        if (!surface) {
            const sim::Vec3 uBody = sim::normalized(sim::localToEcef(game.anchor, px, wy, pz));
            const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(game.nature.sphere.planet, uBody);
            if (hasOcean && col.oceanConnected) {
                const double baseSea = game.waves.seaLevel + game.waves.tideHeight;
                const double bedDepth = std::max(0.05, baseSea - col.ground);
                const double waveSurface = game.waves.seaLevel + sim::sampleWaveField(game.waves, px, pz, bedDepth, true).height;
                if (waveSurface > col.ground + 0.02) surface = waveSurface;
            } else if (col.freshwaterLevel > col.ground + 0.02) {
                surface = col.freshwaterLevel;
            }
        }
        if (surface && prevY > *surface && wy <= *surface) {
            if (!best || *surface > best->contact[1]) {
                best = SplashHit{{px, *surface, pz}};
            }
        }
    };

    const sim::Vec3 origin{pose.position[0], pose.position[1], pose.position[2]};
    // Test exterior solid voxels (surface shell of the body, skipping interior buried cells for speed).
    for (int y = b.min.y; y < b.max.y; ++y) {
        for (int z = b.min.z; z < b.max.z; ++z) {
            for (int x = b.min.x; x < b.max.x; ++x) {
                if (body.piece.voxels[{x, y, z}] == Material::Air) continue;
                const bool interior = x > b.min.x && x + 1 < b.max.x
                    && y > b.min.y && y + 1 < b.max.y
                    && z > b.min.z && z + 1 < b.max.z
                    && body.piece.voxels[{x - 1, y, z}] != Material::Air
                    && body.piece.voxels[{x + 1, y, z}] != Material::Air
                    && body.piece.voxels[{x, y - 1, z}] != Material::Air
                    && body.piece.voxels[{x, y + 1, z}] != Material::Air
                    && body.piece.voxels[{x, y, z - 1}] != Material::Air
                    && body.piece.voxels[{x, y, z + 1}] != Material::Air;
                if (interior) continue;
                const sim::Vec3 localOff{
                    (double(x - b.min.x) + 0.5) * double(VoxelSize),
                    (double(y - b.min.y) + 0.5) * double(VoxelSize),
                    (double(z - b.min.z) + 0.5) * double(VoxelSize),
                };
                const sim::Vec3 wp = origin + rotateByQuat(pose.rotation, localOff);
                const double voxBottomY = wp.y - 0.5 * double(VoxelSize);
                if (voxBottomY > prevBottom + 0.5 * double(VoxelSize)) continue;
                probePoint(wp.x, voxBottomY, wp.z);
            }
        }
    }
    return best;
}

bool hasSolidEditAt(const EditStore& edits, Cell point) {
    const Cell chunk = chunkOf(point);
    const auto it = edits.chunks.find(chunk);
    if (it == edits.chunks.end() || !it->second) return false;
    const Cell local = point - chunk * ChunkSide;
    const uint8_t raw = (*it->second)[size_t((local.y * ChunkSide + local.z) * ChunkSide + local.x)];
    if (raw == Untouched) return false;
    const Material m = static_cast<Material>(raw);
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
        const double bottom = game.physics.verticalExtent(body.id).first;
        lowestMoving = std::min(lowestMoving, bottom);
        const double prevBottom = body.prevBottom;
        const bool hadPrev = body.hasPrevBottom;
        body.prevBottom = bottom;
        body.hasPrevBottom = true;
        if (body.suspended || !hadPrev) continue;
        // Require actual downward crossing of the true local water surface anywhere across the body's horizontal
        // footprint (voxel pools, ocean waves, and freshwater lakes; catches edge contacts too; DREV-051).
        const double impactSpeed = (prevBottom - bottom) / FixedStep;
        if (impactSpeed < 0.5) continue;
        const uint32_t bodyKey = body.id.GetIndexAndSequenceNumber();
        const double energy = 0.5 * double(body.mass) * impactSpeed * impactSpeed;
        if (energy < 20.0 || game.splashedBodies.contains(bodyKey)) continue;
        const Pose bodyPose = game.physics.pose(body.id);
        const std::optional<SplashHit> hit = findLocalSplashHit(game, body, bodyPose, prevBottom, bottom, hasOcean);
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
                         &game.nature.sphere.planet, &game.anchor);
    }
    stepSand(game.sand, game.world, game.water, FixedStep, game.landed, &game.physics, lowestMoving);
    if (!game.landed.empty()) {
        markTerrainChanged(game, game.landed);
        game.landed.clear();
    }
    game.accumulator -= FixedStep;
    game.clock += FixedStep;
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

    // 2. Stash active local water cells & parcels in ECEF (reusing exact original ECEF sub-records whenever
    //    a cell's live volume was untouched, preserving coalesced cells & zero drift across non-mutating ticks; DREV-012).
    WaterBudget savedWaterBudget = game.water.budget;
    uint64_t stashedNow = 0;
    forEachWater(game.water, [&](Cell point, int amount) {
        if (const auto orig = game.waterOrigEcef.find(point); orig != game.waterOrigEcef.end()) {
            int sum = 0;
            for (const StashedWaterCell& rec : orig->second) sum += rec.amount;
            if (sum == amount) {
                for (const StashedWaterCell& rec : orig->second) {
                    game.stashedWater.push_back(rec);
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
    game.waterOrigEcef.clear();
    game.lastWaterProjection = 0;
    game.lastCoastalTick = 0;
    std::erase_if(game.stashedWater, [&](StashedWaterCell& w) {
        if (!withinLocalProjection(nextAnchor, w.ecef)) return false;
        const sim::Vec3 local = sim::ecefToLocal(nextAnchor, w.ecef);
        const Cell base = cellAt({local.x, local.y, local.z});
        // Place only up to each non-solid cell's remaining `WaterUnits` room so `restoreWater` never overflows
        // upward into a solid basalt override; any unplaceable remainder stays cleanly stashed (DREV-012).
        constexpr std::array<Cell, 7> TryOrder{{{0, 0, 0}, {0, 1, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}, {0, -1, 0}}};
        for (Cell d : TryOrder) {
            if (w.amount <= 0) break;
            const Cell cand = base + d;
            if (hasSolidEditAt(game.edits, cand)) continue;
            const int room = WaterUnits - waterAt(game.water, cand);
            if (room <= 0) continue;
            const int put = std::min(w.amount, room);
            const int placed = restoreWater(game.water, cand, put);
            if (placed > 0) {
                game.waterOrigEcef[cand].push_back({w.ecef, placed});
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
    suspendStrays(game);
    if (changed || moved || game.flying) resolveOverlap(game);
    frame.generationMs = game.stream.generationMs;
    frame.streamingMs += millisecondsSince(start);
}

void projectNature(Game& game, Frame& frame, bool recentered, const Footing* cachedFooting) {
    const auto start = Clock::now();
    projectScene(game, frame);
    const Footing footing = cachedFooting ? *cachedFooting : footingAt(game, frame.eye);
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
    // Clear ocean waterLevel only when player is actually beneath a solid cave roof below the natural bed.
    const Position feetNow = game.physics.feet();
    const bool inRoofedCave = footing.ground && feetNow[1] <= *footing.ground - 1.0
        && materialAt(game.world, cellAt({feetNow[0], feetNow[1] + PlayerHeight + 0.25, feetNow[2]})) != Material::Air;
    frame.waterLevel = inRoofedCave ? std::nullopt : footing.water;
    frame.siteReady = frame.localReady = frame.regionReady = true;
    frame.pendingChunks = game.stream.missing + game.stream.arrived.size() + game.view.queue.size();
    frame.pendingCubes = game.cubes.missing;
    frame.farReady = game.cubes.whole;
    frame.farData = game.cubes.shownByData;
    frame.streamingReady = !game.held;
    projectSky(game, frame, footing.ground, recentered, footing.hasColumn ? &footing.column : nullptr);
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
    }
    recentered = maybeRecenter(game, frame) || recentered;
    streamTerrain(game, frame, teleported || recentered);
    streamColliders(game);
    game.held = awaitsGround(game);
    std::optional<Footing> tickFooting;
    Position footingAtPos{};
    if (command.active) {
        if (command.dig || command.place) {
            if (const auto hit = game.physics.aim(command.direction)) editTerrain(game, frame, *hit, command);
            streamColliders(game);
        }
        game.jumpQueued |= command.jump;
        game.accumulator += std::clamp(command.elapsed, 0.0, 0.1);
        const double scale = std::max(1.0, std::hypot(double(command.x), double(command.z)));
        footingAtPos = game.physics.feet();
        tickFooting = footingAt(game, footingAtPos);
        while (game.accumulator + 1e-9 >= FixedStep) move(game, command, scale, *tickFooting);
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
    const bool reuseFooting = tickFooting.has_value()
        && std::hypot(frame.eye[0] - footingAtPos[0], frame.eye[2] - footingAtPos[2]) < 1e-4;
    projectNature(game, frame, recentered, reuseFooting ? &*tickFooting : nullptr);
    const Bounds view = particleView(frame.eye);
    const Cell pAnchor = chunkBounds(chunkOf(cellAt(frame.eye))).min;
    frame.particleOrigin = {pAnchor.x * double(VoxelSize), pAnchor.y * double(VoxelSize), pAnchor.z * double(VoxelSize)};
    projectWaterParticles(frame.particles, game.water, view, frame.particleOrigin);
    projectSand(frame.particles, game.sand, view, frame.particleOrigin);
    frame.water = game.water.budget;
    frame.waterDepth = waterDepth(game.water, {frame.eye[0], frame.eye[1] - (PlayerEyeHeight - 0.035), frame.eye[2]});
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
}

std::vector<Edit> takeEdits(Game& game) { return takeEdits(game.edits); }

} // namespace derivean
