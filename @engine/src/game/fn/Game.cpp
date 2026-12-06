// Cohesive real-time game loop & floating-origin ENU world session coordinator (1007 lines).
#include "game/fn/DebrisSplash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "terrain/fn/BuildHorizonMesh.hpp"
#include "terrain/fn/Terrain.hpp"
#include "weather/constant/Weather.hpp"
#include "game/fn/GameWater.hpp"
#include "game/fn/ImpactExcavation.hpp"
#include "game/fn/TeleportAim.hpp"
#include "game/type/Game.hpp"
#include "game/type/Player.hpp"
#include "game/type/TerrainEdits.hpp"
#include "game/type/WorldProjection.hpp"
#include "game/type/GroundFlows.hpp"
#include "physics/constant/Gravity.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "impacts/fn/ImpactTransport.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "planet/fn/EventLedger.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "water/fn/CoastalWaves.hpp"
#include "water/type/WaterTransfer.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace derivean {
namespace {

constexpr double FixedStep = 1.0 / 120.0;
constexpr double RecenterThreshold = 98304.0;   // m horizontal offset (~0.88° arc) before floating-origin ENU anchor shifts

struct PlanetCascadeSource final : geomorphology::CascadeParentSource {
    std::shared_ptr<const planet::Planet> planet;
};

geomorphology::CascadeSurfaceSample samplePlanetForCascade(const void* ctx, geometry::Vec3 unitDir) noexcept {
    const auto* planet = static_cast<const planet::Planet*>(ctx);
    if (!planet) return {};
    return planet::samplePlanetCascade(*planet, unitDir);
}

std::shared_ptr<const geomorphology::CascadeParentSource> makeCascadeParentSource(const Nature& nature) {
    if (!nature.planetSnapshot) return nullptr;
    const planet::WorldSnapshot snap = planet::currentWorldSnapshot(nature.sphere);
    const planet::PlanetSummary meta = planet::planetMeta(*nature.planetSnapshot);
    auto src = std::make_shared<PlanetCascadeSource>();
    src->planet = nature.planetSnapshot;
    src->seed = meta.seed;
    src->snapshotRevision = snap.metadata.snapshotRevision;
    src->physicsModelVersion = snap.metadata.physicsModelVersion;
    src->seaLevelM = meta.seaLevel;
    src->planetRadiusM = geometry::PlanetRadius;
    src->ageYears = snap.metadata.committedGeologyTimeYears;
    src->sampleCtx = src->planet.get();
    src->sampleFn = &samplePlanetForCascade;
    src->rollingHistory = planet::planetRollingHistory(*src->planet);
    if (snap.riverCrossings) {
        src->riverCrossings.reserve(snap.riverCrossings->size());
        for (const planet::RiverCrossingContract& rc : *snap.riverCrossings) {
            src->riverCrossings.push_back(geomorphology::CascadeRiverCrossing{
                rc.reachId, rc.revision, rc.crossingDir, rc.downstreamDir,
                rc.waterSurfaceElevationM, rc.bedElevationM, rc.dischargeM3Yr,
                rc.isMarineOutlet, rc.impounded, rc.isBoundaryInflow,
            });
        }
    }
    return src;
}

geometry::Vec3 rotateByQuat(Rotation q, geometry::Vec3 v) {
    const geometry::Vec3 u{double(q[0]), double(q[1]), double(q[2])};
    const geometry::Vec3 t = geometry::cross(u, v) * 2.0;
    return v + t * double(q[3]) + geometry::cross(u, t);
}

Rotation basisToQuat(geometry::Vec3 ax, geometry::Vec3 ay, geometry::Vec3 az) {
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

// Authoritative solid check during `reanchorLoadedFrame` (when chunks are unloaded): inspects explicit edits first,
// then falls back to natural generated sphere terrain so restored water never overlaps natural moss/rock (DREV-012).
bool isSolidAfterReanchor(const Game& game, const geometry::TangentAnchor& anchor, Cell point) {
    const Cell chunk = chunkOf(point);
    if (const auto it = game.edits.chunks.find(chunk); it != game.edits.chunks.end() && it->second) {
        const Cell local = point - chunk * ChunkSide;
        const uint8_t raw = it->second->materials[size_t((local.y * ChunkSide + local.z) * ChunkSide + local.x)];
        if (raw != Untouched) {
            const Material m = static_cast<Material>(raw);
            return m != Material::Air && materialInfo(m).matter != Matter::Liquid;
        }
    }
    // Match `sampleBlock` exact `(u, alt = ly)` projection so natural-terrain check agrees voxel-for-voxel
    // with streamed columns at all distances from the anchor (DREV-012).
    const double lx = (double(point.x) + 0.5) * double(VoxelSize);
    const double ly = (double(point.y) + 0.5) * double(VoxelSize);
    const double lz = (double(point.z) + 0.5) * double(VoxelSize);
    const geometry::Vec3 u = geometry::normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
    const terrain::TerrainColumn col = planet::samplePlanetTerrain(game.nature.sphere, u);
    const Material m = terrain::solidAt(col, u, ly);
    return m != Material::Air && materialInfo(m).matter != Matter::Liquid;
}

void stashWaterCell(std::vector<StashedWaterCell>& stash, const WaterOrigins& origins,
                    const geometry::TangentAnchor& anchor, Cell point, int amount) {
    if (const auto orig = origins.find(point); orig != origins.end()) {
        int sum = 0;
        for (const WaterOrigin& rec : orig->second) sum += rec.amount;
        if (sum == amount) {
            for (const WaterOrigin& rec : orig->second)
                stash.push_back({{rec.ecef[0], rec.ecef[1], rec.ecef[2]}, rec.amount});
            return;
        }
    }
    const Position center = cellCenter(point);
    stash.push_back({geometry::localToEcef(anchor, center[0], center[1], center[2]), amount});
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

void move(Game& game, Frame& frame, const Command& command, double scale, const Footing& footing, double calendarAtStep) {
    streamColliders(game);
    // Keep stray suspension coupled to every 120 Hz substep so chunk-boundary behavior never depends on batching (DREV-040).
    suspendStrays(game);
    game.physics.movePlayer(float(FixedStep), playerMove(game, command, scale, footing));
    suspendStrays(game);
    game.jumpQueued = false;

    double lowestMoving = game.physics.feet()[1] + 0.035;
    const bool hasOcean = planet::planetMeta(game.nature.sphere.planet).hasOcean && game.waves.seaLevel > -50000.0;
    for (auto& body : game.bodies) {
        const auto [lo, hi] = game.physics.extent(body.id);
        const Pose bodyPose = game.physics.pose(body.id);
        lowestMoving = std::min(lowestMoving, lo[1]);
        const uint32_t bodyKey = body.id.GetIndexAndSequenceNumber();
        std::optional<DebrisSplash> hit;
        if (!body.suspended && !game.splashedBodies.contains(bodyKey))
            hit = findDebrisSplash(game, body, bodyPose, lo, hi, FixedStep);
        if (!body.suspended && body.prevLo[1] > lo[1] + 0.015) {
            const double fallSpeed = (body.prevLo[1] - lo[1]) / FixedStep;
            if (fallSpeed > 2.2) {
                const Position base{(lo[0] + hi[0]) * 0.5, lo[1], (lo[2] + hi[2]) * 0.5};
                Cell under = cellAt({base[0], base[1] - 0.05, base[2]});
                if (known(game.world, chunkOf(under)) && materialAt(game.world, under) == Material::Air) {
                    // Extruded 7/16..15/16 cover colliders elevate debris above the supporting voxel top.
                    under = under - Cell{0, 1, 0};
                }
                if (known(game.world, chunkOf(under)) && materialAt(game.world, under) != Material::Air) {
                    disturbCoverByDebris(game, base, double(body.mass), fallSpeed, game.lastAirTempC);
                }
            }
        }
        body.prevPose = bodyPose;
        body.prevLo = lo;
        body.prevHi = hi;
        if (hit) {
            const Position& pos = hit->contact;
            game.splashedBodies.insert(bodyKey);
            emitWaveImpulse(game, pos, hit->energy, water::WaveImpulseKind::Splash);
            injectVoxelWaveWake(game.voxelWaves, pos, game.physics.bodyVelocity(body.id).first,
                                std::clamp(std::cbrt(double(body.mass)) * 0.25, 0.5, 2.2),
                                std::clamp(hit->energy * 0.002, 0.35, 1.5));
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
    stepVoxelWaveField(game, FixedStep, calendarAtStep);
    if (game.water.ticks != game.lastCoastalTick) {
        game.lastCoastalTick = game.water.ticks;
        if (hasOcean) {
            stepCoastalWaves(game.water, game.world, game.waves, game.physics.eye(), game.coastalCursor,
                             &game.nature.sphere.planet, &game.anchor, &game.waterFlow);
        }
        if (calendarAtStep > game.lastTsunamiCoastCalendar) {
            stepTsunamiCoast(game.water, game.world, game.nature.sphere, game.anchor, calendarAtStep);
            game.lastTsunamiCoastCalendar = calendarAtStep;
        }
    }
    advanceTerrainGrains(game, frame, FixedStep, lowestMoving);
    game.accumulator -= FixedStep;
    game.clock += FixedStep;
    game.waves.time = game.clock;
}

// Rebuilds transient anchor-local chunk/collider/mesh caches after an ENU anchor shift while preserving all
// persistent world-space state (voxel edits, TakeEdits journal, water, sand, debris, and wave impulses; DREV-012).
void reanchorLoadedFrame(Game& game, const geometry::TangentAnchor& prevAnchor, Frame& frame) {
    const geometry::TangentAnchor& nextAnchor = game.anchor;
    reanchorAshFall(game);
    resetStream(game.stream, game.world, game.anchorEpoch);
    for (Cell key : game.visible) frame.unloaded.push_back(key);
    for (Cell key : game.view.water)
        frame.waterMeshes.push_back({key, {key.x * ChunkMeters, key.y * ChunkMeters, key.z * ChunkMeters}, {}});
    game.visible.clear();
    for (const auto& [seed, missing] : game.supportQueue.waiting) {
        const Position local = cellCenter(seed);
        game.stashedSupportSeeds.push_back(geometry::localToEcef(prevAnchor, local[0], local[1], local[2]));
    }
    game.supportQueue.waiting.clear();
    std::erase_if(game.stashedSupportSeeds, [&](geometry::Vec3 ecef) {
        if (!withinLocalProjection(nextAnchor, ecef)) return false;
        const geometry::Vec3 local = geometry::ecefToLocal(nextAnchor, ecef);
        const Cell seed = cellAt({local.x, local.y, local.z});
        game.supportQueue.waiting.try_emplace(seed, chunkOf(seed));
        return true;
    });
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
        const geometry::Vec3 local = geometry::ecefToLocal(nextAnchor, edit->ecef);
        const Cell target = cellAt({local.x, local.y, local.z});
        setTerrainEdit(game.edits, target, edit->material, edit->priorContact);
        game.editedTiles.insert(tileOf(target));
        game.localEditKeys[target].push_back(key);
    }
    reanchorTerrainCover(game, prevAnchor);

    // 2. Stash active local water cells & parcels in ECEF (reusing exact original ECEF sub-records from
    //    `water.origins` whenever a cell has not been mutated by `addWater`, preserving coalesced 80+100 cells
    //    while invalidating drained/refilled 180->0->180 cells; DREV-012).
    WaterBudget savedWaterBudget = game.water.budget;
    uint64_t stashedNow = 0;
    forEachWater(game.water, [&](Cell point, int amount) {
        stashWaterCell(game.stashedWater, game.water.origins, prevAnchor, point, amount);
        stashedNow += uint64_t(amount);
    });
    for (const auto& [point, amount] : game.water.poreWater)
        stashWaterCell(game.stashedPoreWater, game.water.poreOrigins, prevAnchor, point, amount);
    for (const WaterParcel& p : game.water.parcels) {
        game.stashedParcels.push_back({
            geometry::localToEcef(prevAnchor, p.position[0], p.position[1], p.position[2]),
            geometry::localVectorToEcef(prevAnchor, {p.velocity[0], p.velocity[1], p.velocity[2]}),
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
        const geometry::Vec3 local = geometry::ecefToLocal(nextAnchor, w.ecef);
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
    // Streamed terrain may still be unknown. Keep the stored pore water intact at its projected
    // position so loading or moving the origin cannot grant a second pore capacity.
    std::erase_if(game.stashedPoreWater, [&](const StashedWaterCell& w) {
        if (!withinLocalProjection(nextAnchor, w.ecef)) return false;
        const geometry::Vec3 local = geometry::ecefToLocal(nextAnchor, w.ecef);
        const Cell point = cellAt({local.x, local.y, local.z});
        game.water.poreWater[point] += w.amount;
        game.water.poreOrigins[point].push_back({{w.ecef.x, w.ecef.y, w.ecef.z}, w.amount});
        game.water.pendingPoreRelease.insert(point);
        return true;
    });
    std::erase_if(game.stashedParcels, [&](const StashedWaterParcel& p) {
        if (!withinLocalProjection(nextAnchor, p.ecefPos)) return false;
        const geometry::Vec3 lp = geometry::ecefToLocal(nextAnchor, p.ecefPos);
        const geometry::Vec3 lv = geometry::ecefVectorToLocal(nextAnchor, p.ecefVel);
        game.water.parcels.push_back({{lp.x, lp.y, lp.z}, {lv.x, lv.y, lv.z}, p.amount});
        game.water.budget.airborne += uint64_t(p.amount);
        game.water.budget.stashed -= uint64_t(p.amount);
        return true;
    });

    // 3. Transform wave impulse origins into the new local frame.
    std::erase_if(game.waveImpulses, [&](water::WaveImpulse& imp) {
        const geometry::Vec3 ecef = geometry::localToEcef(prevAnchor, imp.origin.x, imp.origin.y, imp.origin.z);
        if (!withinLocalProjection(nextAnchor, ecef)) return true;
        imp.origin = geometry::ecefToLocal(nextAnchor, ecef);
        return false;
    });
    game.splashedBodies.clear();

    // 4. Stash sand grains in ECEF, preserve deposited/escaped counters, and restore nearby grains.
    const uint64_t savedSandDeposited = game.sand.deposited;
    const uint64_t savedSandEscaped = game.sand.escaped;
    for (const SandGrain& g : game.sand.grains) {
        game.stashedSand.push_back({
            geometry::localToEcef(prevAnchor, g.position[0], g.position[1], g.position[2]),
            geometry::localVectorToEcef(prevAnchor, {g.velocity[0], g.velocity[1], g.velocity[2]}),
            g.material,
            g.sixteenths,
        });
    }
    game.sand = SandState{};
    game.sand.deposited = savedSandDeposited;
    game.sand.escaped = savedSandEscaped;
    game.viscousLava = ViscousLavaState{};
    game.voxelWaves = VoxelWaveState{};
    game.outerVoxelWaves = makeOuterVoxelWaveState();
    game.lastMeshedWaveRevision = 0;
    game.lastMeshedOuterWaveRevision = 0;
    game.lastOuterHoleX = 0x7fffffff;
    game.lastOuterHoleZ = 0x7fffffff;
    game.lastOuterHoleActive = false;
    game.world.thermal.clear();
    std::erase_if(game.stashedSand, [&](const StashedSandGrain& g) {
        if (!withinLocalProjection(nextAnchor, g.ecefPos)) return false;
        const geometry::Vec3 lp = geometry::ecefToLocal(nextAnchor, g.ecefPos);
        const geometry::Vec3 lv = geometry::ecefVectorToLocal(nextAnchor, g.ecefVel);
        game.sand.grains.push_back({{lp.x, lp.y, lp.z}, {lv.x, lv.y, lv.z}, g.material, g.sixteenths});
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
        const geometry::Vec3 ecef = geometry::localToEcef(prevAnchor, pose.position[0], pose.position[1], pose.position[2]);
        const geometry::Vec3 ecefAxisX = geometry::normalized(geometry::localVectorToEcef(prevAnchor, rotateByQuat(pose.rotation, {1.0, 0.0, 0.0})));
        const geometry::Vec3 ecefAxisY = geometry::normalized(geometry::localVectorToEcef(prevAnchor, rotateByQuat(pose.rotation, {0.0, 1.0, 0.0})));
        const geometry::Vec3 ecefLin = geometry::localVectorToEcef(prevAnchor, {linVel[0], linVel[1], linVel[2]});
        const geometry::Vec3 ecefAng = geometry::localVectorToEcef(prevAnchor, {angVel[0], angVel[1], angVel[2]});
        if (!body.piece.voxels.cells.empty()) {
            game.stashedDebris.push_back({ecef, ecefAxisX, ecefAxisY, ecefLin, ecefAng, body.piece});
        }
        frame.retired.push_back(body.id.GetIndexAndSequenceNumber());
        game.physics.removeBody(body.id);
    }
    game.bodies.clear();
    std::erase_if(game.stashedDebris, [&](const StashedDebris& d) {
        if (!withinLocalProjection(nextAnchor, d.ecefPos)) return false;
        const geometry::Vec3 local = geometry::ecefToLocal(nextAnchor, d.ecefPos);
        const geometry::Vec3 lx = geometry::normalized(geometry::ecefVectorToLocal(nextAnchor, d.ecefAxisX));
        const geometry::Vec3 lyRaw = geometry::normalized(geometry::ecefVectorToLocal(nextAnchor, d.ecefAxisY));
        const geometry::Vec3 lz = geometry::normalized(geometry::cross(lx, lyRaw));
        const geometry::Vec3 ly = geometry::cross(lz, lx);
        const geometry::Vec3 lv = geometry::ecefVectorToLocal(nextAnchor, d.ecefLinVel);
        const geometry::Vec3 av = geometry::ecefVectorToLocal(nextAnchor, d.ecefAngVel);
        const Pose restoredPose{{local.x, local.y, local.z}, basisToQuat(lx, ly, lz)};
        spawnDebrisPiece(game, frame, d.piece, restoredPose, {lv.x, lv.y, lv.z}, {av.x, av.y, av.z});
        return true;
    });
    game.latestClouds.reset();
    game.mesoValid = false;
    ++game.horizonJobs.tickets;
    game.horizonJobs.inFlight = false;
    game.horizonJobs.dirty = true;
    game.horizonJobs.latest.reset();
    game.horizonJobs.publishedEpoch = 0;
    game.horizonJobs.publishedGeologyRevision = 0;
    game.horizonJobs.publishedCascadeRevision = 0;
    game.horizonJobs.publishedTicket = 0;
    game.horizonJobs.lastCenterX = 1e30;
    game.horizonJobs.lastCenterZ = 1e30;
    game.horizonJobs.lastCascadeBuildClock = -1e9;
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

    const geometry::TangentAnchor prevAnchor = game.anchor;
    flushEdits(game);
    const geometry::Vec3 ecefFeet = geometry::localToEcef(prevAnchor, feet[0], feet[1], feet[2]);
    // Parallel-transport the local tangent basis smoothly across poles with zero 90° yaw jump (DREV-034).
    const geometry::TangentAnchor next = geometry::transportAnchor(prevAnchor, geometry::normalized(ecefFeet));
    const geometry::Vec3 localFeet = geometry::ecefToLocal(next, ecefFeet);

    ensurePlayableFloor(game.world, localFeet.y);
    game.anchor = next;
    ++game.anchorEpoch;
    if (game.cascade && game.cascadeSource) {
        game.cascade->setFocus(next.up, game.cascadeSource);
        game.cascadeRevision = game.cascade->cascadeRevision();
        game.lastPlayerSiteTile = game.cascade->tryGetActiveTile(next.up, geomorphology::CascadeTier::Site).get();
    }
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
    for (const LoadedChunk& chunk : game.stream.loaded) {
        if (chunk.refreshed) game.dirtyColliders.insert(chunk.key);
        if (chunk.occupied) seedChunkLavaThermal(game, chunk.key, chunk.meshed);
    }
    retryTerrainSupport(game, frame);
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
                            // A projection collision is geometric. Any volume without a connected destination
                            // keeps its original position in the stash for a later reanchor.
                            if (displaceWater(game.water, game.world, p)) continue;
                            const int held = waterAt(game.water, p);
                            stashWaterCell(game.stashedWater, game.water.origins, game.anchor, p, held);
                            addWater(game.water, p, -held);
                            game.water.budget.stashed += uint64_t(held);
                        }
                    }
        }
    }
    restoreTerrainCover(game);
    suspendStrays(game);
    if (changed || moved || game.flying) resolveOverlap(game);
    frame.generationMs = game.stream.generationMs;
    frame.streamingMs += millisecondsSince(start);
}

void projectNature(Game& game, Frame& frame, bool recentered, bool teleported,
                   const terrain::TerrainColumn* cachedColumn, double elapsed) {
    const auto start = Clock::now();
    const Footing footing = footingAt(game, frame.eye, cachedColumn);
    const std::optional<double> solidGround = footing.ground
        ? std::optional<double>(std::max(*footing.ground, terrain::solidSurface(footing.column)))
        : std::nullopt;
    const double clearance = solidGround ? frame.eye[1] - *solidGround : 0.0;
    const Position velocity = game.physics.velocity();

    frame.ground = solidGround;
    frame.playerVelocity = velocity;
    // Clear ocean waterLevel only when player is actually beneath a solid cave roof below the natural bed.
    const Position feetNow = game.physics.feet();
    const bool inRoofedCave = footing.ground && feetNow[1] <= *footing.ground - 1.0
        && materialAt(game.world, cellAt({feetNow[0], feetNow[1] + PlayerHeight + 0.25, feetNow[2]})) != Material::Air;
    Cell underFeet = cellAt({feetNow[0], feetNow[1] - 0.05, feetNow[2]});
    if (known(game.world, chunkOf(underFeet)) && materialAt(game.world, underFeet) == Material::Air) {
        underFeet = underFeet - Cell{0, 1, 0};
    }
    const Material voxelUnder = known(game.world, chunkOf(underFeet)) ? materialAt(game.world, underFeet) : Material::Air;
    const bool physicsGrounded = game.physics.onGround();
    const bool onFrozenLake = !inRoofedCave && !physicsGrounded && voxelUnder == Material::Air
        && footing.walkableIce && !footing.overOcean && footing.water
        && velocity[1] <= 0.15
        && feetNow[1] <= *footing.water + 0.06
        && feetNow[1] >= *footing.water - 0.15;
    const auto surfaceCover = coverAt(game.world.cover, underFeet);
    frame.groundSubstrate = voxelUnder != Material::Air ? voxelUnder : terrain::surfaceMaterial(footing.column);
    frame.groundCoverSteps = onFrozenLake ? 0 : surfaceCover.steps;
    frame.groundSecondary = onFrozenLake ? Material::Air : surfaceCover.secondary;
    frame.groundSecondarySteps = onFrozenLake ? 0 : surfaceCover.secondarySteps;
    frame.groundMoisture = onFrozenLake ? 0.0f : coverMoistureFrac(surfaceCover);
    frame.groundMaterial = onFrozenLake ? Material::Ice
        : surfaceCover.steps ? surfaceCover.material
        : frame.groundSubstrate;
    frame.onGround = !game.flying && !game.held && (physicsGrounded || onFrozenLake);
    const double impactVelY = game.lastVelY;
    const bool landedHard = !recentered && frame.onGround && !game.lastOnGround && impactVelY < -2.2;
    if (landedHard) {
        const float landEnergy = static_cast<float>(std::clamp((-impactVelY - 2.0) / 10.0, 0.25, 1.0));
        frame.impacts.push_back({feetNow, frame.groundMaterial, landEnergy, ImpactKind::Land});
    }
    game.lastOnGround = frame.onGround;
    game.lastVelY = velocity[1];

    // Step cellular 1/16 viscous lava thermal physics and active 1/16 deformable cover (80 kg load, wind, moisture/thaw)
    // BEFORE the single scene projection pass so dirtyTerrain, dirtyColliders, and view.queue flush together.
    if (elapsed > 0.0) {
        const double airK = footing.column.temperatureK;
        const double airTempC = airK - 273.15;
        game.lastAirTempC = airTempC;
        const Position wind{game.windX, 0.0, game.windZ};
        const double sunElev = std::clamp(frame.sun[1], -1.0, 1.0);
        stepViscousLava(game, elapsed, airK);
        disturbLooseCoverByPlayer(game, feetNow, velocity, wind, frame.onGround, landedHard,
                                  impactVelY, double(Gravity), elapsed, airTempC);
        stepWindLooseCover(game, feetNow, wind, elapsed, airTempC);
        stepCoverMoistureAndPhase(game, feetNow, airTempC, wind, sunElev, elapsed);
        if (!game.dirtyColliders.empty()) streamColliders(game);
    }

    projectScene(game, frame);
    advanceCubes(game.cubes, game.nature, game.anchor, game.anchorEpoch, frame.eye, clearance,
                 std::hypot(velocity[0], velocity[1], velocity[2]), frame.cubes);
    for (int level = FinestCubes; level <= CoarsestCubes; ++level) {
        const CubeLevel& held = game.cubes.levels[size_t(level - FinestCubes)];
        frame.cubeLevels.push_back({level, held.wanted, held.held, held.settled, held.box});
    }
    frame.streamingMs += millisecondsSince(start);

    if (const auto vw = sampleVoxelWaveSurface(game.voxelWaves, frame.eye[0], frame.eye[2]); vw && !inRoofedCave) {
        frame.waterLevel = vw->surfaceY;
        frame.overOcean = vw->openOcean;
        frame.overMarinePool = !vw->openOcean && vw->saline;
    } else {
        frame.waterLevel = inRoofedCave ? std::nullopt : footing.water;
        frame.overOcean = !inRoofedCave && footing.overOcean;
        frame.overMarinePool = frame.waterLevel.has_value() && !frame.overOcean && footing.overMarinePool;
    }
    if (game.cascade) {
        const geometry::Vec3 eyeDir = geometry::normalized(
            game.anchor.up * game.anchor.radius + game.anchor.east * frame.eye[0] + game.anchor.south * frame.eye[2]);
        frame.regionReady = game.cascade->hasReadyTile(eyeDir, geomorphology::CascadeTier::Region);
        frame.localReady = game.cascade->hasReadyTile(eyeDir, geomorphology::CascadeTier::Local);
        frame.siteReady = game.cascade->hasReadyTile(eyeDir, geomorphology::CascadeTier::Site);
    } else {
        frame.siteReady = frame.localReady = frame.regionReady = true;
    }
    frame.pendingChunks = game.stream.missing + game.stream.arrived.size() + game.view.queue.size();
    frame.pendingCubes = game.cubes.missing;
    frame.farReady = game.cubes.whole;
    frame.farData = game.cubes.shownByData;
    frame.streamingReady = !game.held;
    projectWaterState(game, frame);
    projectSky(game, frame, solidGround, recentered, &footing.column, teleported);
}

struct CalendarAdvance {
    bool jumped{};
    double afterJumpSeconds{};
};

CalendarAdvance turnCalendar(Game& game, const Command& command) {
    const double closeoutDt = (std::isfinite(command.calendarCloseout) && command.calendarCloseout > 0.0)
        ? std::min(command.calendarCloseout, MaxCalendarStepSeconds)
        : 0.0;
    game.calendar.seconds += closeoutDt;
    const double before = game.calendar.seconds;
    if (command.calendarTarget && std::isfinite(*command.calendarTarget))
        game.calendar.seconds = std::max(game.calendar.seconds, *command.calendarTarget);
    else
        game.calendar.seconds += std::max(0.0, command.timeJump);
    const double afterJump = game.calendar.seconds;
    const bool jumped = afterJump - before > 60.0;
    if (command.active) {
        const double rate = std::clamp(command.timeRate, 0.0, 1.0);
        const double rawCalendarDt = command.calendarElapsed.value_or(command.elapsed);
        const double calendarDt = (std::isfinite(rawCalendarDt) && rawCalendarDt > 0.0)
            ? std::min(rawCalendarDt, MaxCalendarStepSeconds)
            : 0.0;
        game.calendar.seconds += rate * calendarDt;
    }
    return {jumped, afterJump};
}

bool awaitsSeaIce(const Game& game) {
    if (game.flying) return false;
    const Position feet = game.physics.feet();
    const Cell here = chunkOf(cellAt({feet[0], feet[1] + 0.5 * PlayerHeight, feet[2]}));
    bool settled = true;
    for (int y = -1; y <= 1 && settled; ++y)
        for (int z = -1; z <= 1 && settled; ++z)
            for (int x = -1; x <= 1 && settled; ++x) {
                const Cell key = here + Cell{x, y, z};
                settled = known(game.world, key) && (!game.world.chunks.contains(key) || game.terrain.contains(key));
            }
    if (settled) return false;
    planet::QueryHint hint{};
    for (int dz = -1; dz <= 1; ++dz)
        for (int dx = -1; dx <= 1; ++dx) {
            const double lx = feet[0] + dx * ChunkMeters, lz = feet[2] + dz * ChunkMeters;
            const geometry::Vec3 u = geometry::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * lx + game.anchor.south * lz);
            const terrain::TerrainColumn col = planet::samplePlanetTerrain(game.nature.sphere, u, &hint);
            if (col.seaIceThicknessM > 0.0 && feet[1] - col.seaIceTopM <= 10.0) return true;
        }
    return false;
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

constexpr uint64_t packHorizonTerrainRevision(uint64_t geologyRev,
                                              uint64_t snapshotRev,
                                              uint64_t depositRev) noexcept {
    // Packs monotonic authoritative terrain revisions into a single 64-bit fence:
    // [63..44] geologyRevision (20 bits), [43..22] planetSnapshotRevision (22 bits), [21..0] volcanicDepositRevision (22 bits).
    return ((geologyRev & 0xFFFFFu) << 44)
         | ((snapshotRev & 0x3FFFFFu) << 22)
         | (depositRev & 0x3FFFFFu);
}

// Publishes the latest immutable concentric distant terrain LOD mesh and schedules non-blocking background rebuilds
// on landing, teleport, geology/snapshot/deposit update, cascade refinement, anchor shift, or travel > 96 m.
void advanceHorizonMesh(Game& game, Frame& frame, bool forceRebuild) {
    constexpr double RebuildMoveMeters = 96.0;
    constexpr double CenterSnapMeters = 16.0;
    constexpr double CascadeCoalesceSeconds = 0.35;

    // Publish any unthrottled planet snapshot update BEFORE revision comparison so stationary observers
    // immediately observe authoritative surface/deposit updates without breaking GroundFlows' publication cadence.
    if (!game.nature.planetSnapshot
        || (game.groundFlows.pending.empty()
            && game.nature.planetSnapshotRevision != game.nature.sphere.snapshotRevision)) {
        game.nature.publishPlanetSnapshot();
    }

    auto& hq = game.horizonJobs;
    const uint64_t geoRev = game.nature.sphere.geologyRevision;
    const uint64_t snapRev = game.nature.planetSnapshotRevision;
    const auto* snapDeposits = game.nature.planetSnapshot
        ? planet::planetVolcanicDeposits(*game.nature.planetSnapshot)
        : nullptr;
    const uint64_t depRev = snapDeposits ? snapDeposits->revision : 0u;
    const uint64_t terrainRev = packHorizonTerrainRevision(geoRev, snapRev, depRev);
    const uint64_t casRev = game.cascadeRevision;

    if (hq.finished) {
        for (auto& res : hq.finished->collect()) {
            if (res.ticket == hq.tickets) {
                hq.inFlight = false;
            }
            if (res.anchorEpoch != game.anchorEpoch || !res.mesh || res.mesh->empty()) {
                continue;
            }
            const bool hasPublished = (hq.latest && hq.publishedEpoch == game.anchorEpoch);
            const bool terrainCurrent = (res.geologyRevision == terrainRev);
            if (!terrainCurrent && hasPublished) {
                continue;
            }
            bool accept = false;
            if (!hasPublished) {
                // Never starve an empty horizon when cascadeRevision advances while an async build is in flight.
                accept = true;
            } else if (res.ticket > hq.publishedTicket) {
                const bool originChanged =
                    std::abs(res.mesh->origin[0] - hq.latest->origin[0]) > 1e-3
                    || std::abs(res.mesh->origin[2] - hq.latest->origin[2]) > 1e-3;
                const bool terrainAdvanced = (res.geologyRevision != hq.publishedGeologyRevision);
                const bool cascadeAdvanced = (res.cascadeRevision > hq.publishedCascadeRevision);
                const bool cascadeCurrent = (res.cascadeRevision == casRev);
                const bool cascadeNonRegressing = (res.cascadeRevision >= hq.publishedCascadeRevision);
                if (cascadeNonRegressing && (terrainAdvanced || cascadeAdvanced || cascadeCurrent || originChanged)) {
                    accept = true;
                }
            }
            if (accept) {
                hq.latest = std::move(res.mesh);
                ++hq.publishedRevision;
                hq.publishedEpoch = res.anchorEpoch;
                hq.publishedGeologyRevision = res.geologyRevision;
                hq.publishedCascadeRevision = res.cascadeRevision;
                hq.publishedTicket = res.ticket;
            }
        }
    }

    const double eyeX = frame.eye[0];
    const double eyeZ = frame.eye[2];
    const double moved = std::hypot(eyeX - hq.lastCenterX, eyeZ - hq.lastCenterZ);
    const bool hasPublished = (hq.latest && hq.publishedEpoch == game.anchorEpoch);
    const bool snapshotStale = (hq.lastGeologyRevision != terrainRev)
        || (!hq.inFlight && hasPublished && hq.publishedGeologyRevision != terrainRev);
    const bool cascadeStale = (hq.lastCascadeRevision != casRev)
        || (!hq.inFlight && hasPublished && hq.publishedCascadeRevision != casRev);
    const bool cascadeDue = cascadeStale
        && ((game.clock - hq.lastCascadeBuildClock) >= CascadeCoalesceSeconds);
    const bool movedFar = moved > RebuildMoveMeters;
    const bool hardStale = forceRebuild || hq.dirty || !hasPublished
        || (hq.lastEpoch != game.anchorEpoch) || snapshotStale;
    const bool needBuild = hardStale || movedFar || cascadeDue;

    if (needBuild && (!hq.inFlight || hardStale)) {
        if (auto planetSnap = game.nature.planetSnapshot) {
            const double cx = std::floor(eyeX / CenterSnapMeters + 0.5) * CenterSnapMeters;
            const double cz = std::floor(eyeZ / CenterSnapMeters + 0.5) * CenterSnapMeters;
            const uint64_t ticket = ++hq.tickets;
            const uint64_t epoch = game.anchorEpoch;
            const geometry::TangentAnchor anchor = game.anchor;
            auto cascadeSnap = game.cascade;
            hq.dirty = false;
            hq.lastCenterX = cx;
            hq.lastCenterZ = cz;
            hq.lastEpoch = epoch;
            hq.lastGeologyRevision = terrainRev;
            hq.lastCascadeRevision = casRev;
            hq.lastCascadeBuildClock = game.clock;

            core::Workers* pool = game.nature.crew ? &*game.nature.crew : game.nature.bgCrew();
            const bool buildSync = !hasPublished || !pool || !hq.finished;
            if (!buildSync) {
                hq.inFlight = true;
                auto mailbox = hq.finished;
                pool->submit([planetSnap = std::move(planetSnap), cascadeSnap = std::move(cascadeSnap),
                              anchor, cx, cz, ticket, epoch, terrainRev, casRev,
                              mailbox = std::move(mailbox)]() mutable {
                    auto mesh = std::make_shared<HorizonMeshData>(
                        buildHorizonMesh(*planetSnap, anchor, cx, cz, HorizonMeshConfig{}, cascadeSnap.get()));
                    mesh->anchorEpoch = epoch;
                    mesh->revision = ticket;
                    mailbox->post(HorizonMeshJobResult{ticket, epoch, terrainRev, casRev, std::move(mesh)});
                }, 2);
            } else {
                hq.inFlight = false;
                auto mesh = std::make_shared<HorizonMeshData>(
                    buildHorizonMesh(*planetSnap, anchor, cx, cz, HorizonMeshConfig{}, cascadeSnap.get()));
                mesh->anchorEpoch = epoch;
                mesh->revision = ticket;
                if (!mesh->empty()) {
                    hq.latest = std::move(mesh);
                    ++hq.publishedRevision;
                    hq.publishedEpoch = epoch;
                    hq.publishedGeologyRevision = terrainRev;
                    hq.publishedCascadeRevision = casRev;
                    hq.publishedTicket = ticket;
                }
            }
        }
    }

    frame.horizonMesh = hq.latest;
    frame.horizonMeshRevision = hq.publishedRevision;
}

} // namespace

Game::Game(const PlanetOptions& options, const planet::Planet* checkpoint,
           const NatureProgressCallback& onProgress, const std::atomic<bool>* cancel)
    : nature(NatureOptions{options.seed, options.age, options.threads, 42, options.checkpointPublished},
             checkpoint, onProgress, cancel),
      calendar{options.age, 0} {
    if (cancel && cancel->load(std::memory_order_relaxed)) return;
    if (onProgress) onProgress({0.95f, "Finding landing site", options.age, options.age});
    calendar.seconds = nature.sphere.instant.seconds;
    lastTsunamiCoastCalendar = calendar.seconds;
    world.streamed.emplace();
    stream.finished = std::make_shared<Mailbox<ColumnResult>>();
    cubes.reach = std::clamp(options.cubeReach, 64, 256);
    cubes.finished = std::make_shared<Mailbox<CubeColumn>>();
    colliders.finished = std::make_shared<Mailbox<ShapeResult>>();
    cloudJobs.finished = std::make_shared<Mailbox<CloudJobResult>>();
    waterFlowJobs.finished = std::make_shared<Mailbox<WaterFlowJobResult>>();
    airJobs.finished = std::make_shared<Mailbox<AirJobResult>>();
    horizonJobs.finished = std::make_shared<Mailbox<HorizonMeshJobResult>>();
    // Share one playable floor across spawn, column voxel streaming, void recovery, and WorldInfo:
    // keep WorldFloor (-8192 m) on mature worlds and extend smoothly when young Hadean surfaces sit deeper (DREV-036).
    core::Workers* fastPool = nature.crew ? &*nature.crew : nullptr;
    SphereStart start = findSphereStart(nature.sphere, options.spawn, -1e9, fastPool, options.landingSphere);

    // Initialize the cubed-sphere cascade cache, build the Region -> Local -> Site landing stack on P-cores,
    // precompute surrounding tiles on E-cores, and attach live queries before computing final spawn elevation.
    CascadeCacheConfig casCfg{};
    casCfg.backgroundThreads = options.threads == 1 ? 1u : 2u;
    cascade = std::make_shared<CascadeCacheService>(casCfg);
    cascadeSource = makeCascadeParentSource(nature);
    if (cascadeSource) {
        CascadeProgressCallback casProgress{};
        if (onProgress) {
            casProgress = [&](const CascadeLandingProgress& p) {
                onProgress({0.95f + 0.04f * std::clamp(p.fraction, 0.0f, 1.0f), "Refining landing terrain", options.age, options.age});
            };
        }
        (void)cascade->buildLandingStack(start.anchor.up, cascadeSource, fastPool, std::move(casProgress));
        nature.sphere.cascade = cascade;
        cascadeRevision = cascade->cascadeRevision();
        lastPlayerSiteTile = cascade->tryGetActiveTile(start.anchor.up, geomorphology::CascadeTier::Site).get();

        const terrain::TerrainColumn landedCol = planet::samplePlanetTerrain(nature.sphere, start.anchor.up);
        const double solidTop = terrain::solidSurface(landedCol);
        start.feet[1] = std::max(solidTop, terrain::waterSurface(landedCol) - 1.3) + 0.1;
    }

    world.voidLevel = start.feet[1] < WorldFloor + 256.0
        ? std::min(WorldFloorLevel, int(std::floor((start.feet[1] - 512.0) / ChunkMeters)))
        : WorldFloorLevel;
    start.feet[1] = std::max(start.feet[1], (double(world.voidLevel) * ChunkMeters + 2.0) + 0.1);
    anchor = start.anchor;
    spawn = start.feet;
    waves.seaLevel = planet::planetMeta(nature.sphere.planet).seaLevel;
    physics.bindWorkers(nature.crew ? &*nature.crew : nullptr);
    physics.returnPlayer(spawn);
}

Game::~Game() {
    if (cascade) cascade->stop();
    nature.sphere.cascade.reset();
    physics.bindWorkers(nullptr);
}

Frame advance(Game& game, const Command& command) {
    const auto start = Clock::now();
    Frame frame{};
    bool recentered = false;
    bool teleported = command.teleport.has_value();
    if (command.teleportSphere) {
        const geometry::TangentAnchor prevAnchor = game.anchor;
        flushEdits(game);
        const geometry::Vec3 u = geometry::normalized(*command.teleportSphere);
        if (game.cascade && game.cascadeSource) {
            core::Workers* fastPool = game.nature.crew ? &*game.nature.crew : nullptr;
            (void)game.cascade->buildLandingStack(u, game.cascadeSource, fastPool);
            game.cascadeRevision = game.cascade->cascadeRevision();
            game.lastPlayerSiteTile = game.cascade->tryGetActiveTile(u, geomorphology::CascadeTier::Site).get();
        }
        const terrain::TerrainColumn col = planet::samplePlanetTerrain(game.nature.sphere, u);
        const double surface = std::max(terrain::solidSurface(col), terrain::waterSurface(col));
        ensurePlayableFloor(game.world, surface);
        const double feetY = surface + (game.flying ? 60.0 : 2.5);
        game.anchor = geometry::anchorAt(u);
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
                const geometry::TangentAnchor prevAnchor = game.anchor;
                flushEdits(game);
                if (game.cascade && game.cascadeSource) {
                    game.cascade->setFocus(dest->sphereDir, game.cascadeSource);
                    game.cascadeRevision = game.cascade->cascadeRevision();
                    game.lastPlayerSiteTile = game.cascade->tryGetActiveTile(dest->sphereDir, geomorphology::CascadeTier::Site).get();
                }
                game.anchor = geometry::transportAnchor(prevAnchor, dest->sphereDir);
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
    const CalendarAdvance calAdv = turnCalendar(game, command);
    frame.timeJumped = calAdv.jumped;

    // Collect any completed background T42 atmospheric & global-weather atlas step before advancing.
    // Enforce (ticket, baseGeologyRevision, safeHorizon) fence so stale or boundary-crossing
    // pre-commit weather jobs are cleanly discarded.
    const double preCollectSafeHorizon = planet::safeAsyncWeatherHorizonSeconds(
        game.nature.sphere, game.calendar.seconds);
    if (game.airJobs.finished) {
        auto done = game.airJobs.finished->collect();
        std::optional<AirJobResult> latest;
        for (auto& res : done) {
            if (res.ticket == game.airJobs.tickets) {
                game.airJobs.inFlight = false;
                if (res.baseGeologyRevision == game.nature.sphere.geologyRevision
                    && res.air.timeSeconds <= preCollectSafeHorizon) {
                    latest = std::move(res);
                }
            }
        }
        if (latest) {
            game.nature.sphere.air = std::move(latest->air);
            volcanism::mergeVolcanicFlowWeather(
                game.nature.sphere.volcanicFlows, latest->volcanicWeatherHistory);
            game.nature.publishAirSnapshot();
            game.pendingGlobalWeatherAirTime = game.nature.sphere.air.timeSeconds;
            game.pendingGlobalWeather = std::move(latest->globalWeather);
        }
    }

    const bool commitDue = !game.nature.sphere.geologyHalted
                        && planet::geologyCommitDueBefore(game.nature.sphere, game.calendar.seconds);
    const bool syncAirDue = commitDue || frame.timeJumped || game.weatherMapAirTime < -1e17 || !game.nature.bgCrew()
                         || !game.nature.planetSnapshot
                         || !game.airJobs.finished;
    core::Workers* syncWorkers = game.nature.crew ? &*game.nature.crew : nullptr;
    bool geologyChanged = false;
    bool groundFlowsAdvanced = false;
    const auto* preAdvanceDeposits = planet::activeVolcanicDeposits(game.nature.sphere);
    const uint64_t preAdvanceDepositRev = preAdvanceDeposits ? preAdvanceDeposits->revision : 0;
    if (syncAirDue) {
        ++game.airJobs.tickets;
        game.airJobs.inFlight = false;
        game.pendingGlobalWeather.reset();
        const double prevAirT = game.nature.sphere.air.timeSeconds;
        geologyChanged = planet::advanceWorld(game.nature.sphere, game.calendar.seconds, 8, syncWorkers);
        if (geologyChanged || game.nature.sphere.air.timeSeconds != prevAirT) game.nature.publishAirSnapshot();
    } else {
        geologyChanged = planet::advanceWorld(game.nature.sphere, game.calendar.seconds, 0, syncWorkers);
        if (geologyChanged) {
            ++game.airJobs.tickets;
            game.airJobs.inFlight = false;
            game.pendingGlobalWeather.reset();
            planet::advanceWorld(game.nature.sphere, game.calendar.seconds, 8, syncWorkers);
            game.nature.publishAirSnapshot();
        } else {
            // Advance live volcanic flows BEFORE dispatching async weather so ashDebits cover
            // every weather step window [t0, t0 + WeatherStepSeconds] before stepWorldWeather runs.
            advanceGroundFlows(game);
            groundFlowsAdvanced = true;
            if (!game.airJobs.inFlight) {
                const double safeTargetSec = std::min(
                    game.calendar.seconds,
                    planet::safeAsyncWeatherHorizonSeconds(game.nature.sphere, game.calendar.seconds));
                const double debitedTargetSec = game.nature.sphere.volcanicFlows.initialized
                    ? std::min(safeTargetSec, game.nature.sphere.volcanicFlows.solvedSeconds)
                    : safeTargetSec;
                if ((debitedTargetSec - game.nature.sphere.air.timeSeconds) >= weather::WeatherStepSeconds) {
                    if (game.nature.planetSnapshotRevision != game.nature.sphere.snapshotRevision) {
                        game.nature.publishPlanetSnapshot();
                    }
                    const uint64_t ticket = ++game.airJobs.tickets;
                    const uint64_t baseGeoRev = game.nature.sphere.geologyRevision;
                    const double targetSec = debitedTargetSec;
                    const astronomy::Instant baseInstant = game.nature.sphere.instant;
                    auto planetSnap = game.nature.planetSnapshot;
                    auto airCopy = std::make_shared<weather::SpectralAir>(game.nature.sphere.air);
                    auto geoSites = game.nature.sphere.geoSites;
                    volcanism::VolcanicFlowState ashSnap{.ashDebits = game.nature.sphere.volcanicFlows.ashDebits};
                    std::vector<std::pair<int32_t, geometry::Vec3>> weatherTargets;
                    weatherTargets.reserve(geoSites.size() + game.nature.sphere.volcanicFlows.regions.size());
                    auto addTarget = [&](int32_t cell, geometry::Vec3 dir) {
                        for (const auto& t : weatherTargets) if (t.first == cell) return;
                        weatherTargets.emplace_back(cell, dir);
                    };
                    for (const auto& site : geoSites) {
                        if (site.kind == seismology::GeoEventKind::Eruption && !site.submarine) {
                            addTarget(site.cell, site.unitDir);
                        }
                    }
                    for (const auto& [siteId, region] : game.nature.sphere.volcanicFlows.regions) {
                        addTarget(siteId, region.anchor.up);
                    }
                    auto mailbox = game.airJobs.finished;
                    game.airJobs.inFlight = true;
                    game.nature.bgCrew()->submit([ticket, baseGeoRev, targetSec, baseInstant, planetSnap = std::move(planetSnap),
                                                  airCopy = std::move(airCopy), geoSites = std::move(geoSites),
                                                  ashSnap = std::move(ashSnap), weatherTargets = std::move(weatherTargets),
                                                  mailbox = std::move(mailbox)]() mutable {
                        const double datumM = planet::planetMeta(*planetSnap).weatherDatumM;
                        std::vector<double> altAboveDatum;
                        altAboveDatum.reserve(weatherTargets.size());
                        for (const auto& [siteId, dir] : weatherTargets) {
                            (void)siteId;
                            const double groundM = planet::samplePlanetTerrain(
                                *planetSnap, dir, nullptr, volcanism::VolcanicFlowCellM).ground;
                            altAboveDatum.push_back(groundM - datumM);
                        }
                        std::map<int32_t, std::vector<volcanism::VolcanicFlowWeather>> weatherHistory;
                        auto captureWeather = [&]() {
                            if (airCopy->basis.nLat <= 0) return;
                            for (size_t i = 0; i < weatherTargets.size(); ++i) {
                                const auto ambient = weather::sampleAmbientSpectralAir(
                                    *airCopy, weatherTargets[i].second, altAboveDatum[i]);
                                weatherHistory[weatherTargets[i].first].push_back({
                                    ambient.temperature,
                                    length(ambient.wind),
                                    ambient.precipitation * (1.0 - ambient.snowShare),
                                    airCopy->timeSeconds});
                            }
                        };
                        for (int done = 0; done < 8 && (targetSec - airCopy->timeSeconds) >= weather::WeatherStepSeconds; ++done) {
                            captureWeather();
                            const astronomy::Instant sub{.epoch = baseInstant.epoch, .seconds = airCopy->timeSeconds, .age = baseInstant.age};
                            planet::stepWorldWeather(*airCopy, *planetSnap, geoSites, sub, weather::WeatherStepSeconds, nullptr, &ashSnap);
                        }
                        captureWeather();
                        GlobalWeatherMap gw = packGlobalWeatherSnapshot(*airCopy);
                        mailbox->post(AirJobResult{ticket, baseGeoRev, std::move(*airCopy), std::move(gw), std::move(weatherHistory)});
                    }, -6);
                }
            }
        }
    }
    if (geologyChanged) {
        const geometry::TangentAnchor prevAnchor = game.anchor;
        flushEdits(game);
        game.nature.publishPlanetSnapshot();
        game.cascadeSource = makeCascadeParentSource(game.nature);
        if (game.cascade && game.cascadeSource) {
            (void)game.cascade->buildLandingStack(game.anchor.up, game.cascadeSource, syncWorkers);
            game.cascadeRevision = game.cascade->cascadeRevision();
            game.lastPlayerSiteTile = game.cascade->tryGetActiveTile(game.anchor.up, geomorphology::CascadeTier::Site).get();
        }
        ++game.anchorEpoch;
        reanchorLoadedFrame(game, prevAnchor, frame);
    } else if (!groundFlowsAdvanced) {
        const auto* postAdvanceDeposits = planet::activeVolcanicDeposits(game.nature.sphere);
        const uint64_t postAdvanceDepositRev = postAdvanceDeposits ? postAdvanceDeposits->revision : 0;
        if (postAdvanceDepositRev != preAdvanceDepositRev) {
            constexpr double FullRegionRadiusM = volcanism::VolcanicFlowCellM * double(volcanism::VolcanicFlowHalfCells);
            for (const auto& [siteId, region] : game.nature.sphere.volcanicFlows.regions) {
                (void)siteId;
                game.groundFlows.pending.push_back({region.anchor.up, FullRegionRadiusM});
            }
        }
        if (game.nature.planetSnapshotRevision != game.nature.sphere.snapshotRevision) {
            game.nature.publishPlanetSnapshot();
        }
    }
    if (!groundFlowsAdvanced) {
        advanceGroundFlows(game);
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
    if (game.cascade) {
        uint64_t liveRev = game.cascadeRevision;
        bool overflowed = false;
        const std::vector<CascadePublicationEvent> events = game.cascade->publishedSince(
            game.cascadeRevision, liveRev, overflowed);
        if (liveRev != game.cascadeRevision) {
            game.cascadeRevision = liveRev;
            const Position feetNow = game.physics.feet();
            const geometry::Vec3 playerDir = geometry::normalized(
                game.anchor.up * game.anchor.radius + game.anchor.east * feetNow[0] + game.anchor.south * feetNow[2]);
            const auto siteTile = game.cascade->tryGetActiveTile(playerDir, geomorphology::CascadeTier::Site);
            if (siteTile) game.lastPlayerSiteTile = siteTile.get();
            std::vector<geometry::TileKey> publishedKeys;
            publishedKeys.reserve(events.size());
            for (const auto& ev : events) {
                if (!ev.fullReset && geometry::isValidTileKey(ev.key)) publishedKeys.push_back(ev.key);
            }
            if (overflowed || !publishedKeys.empty()) {
                invalidateTerrainForCascadeTiles(game.stream, game.anchor, publishedKeys, liveRev, overflowed);
            }
        }
    }
    streamTerrain(game, frame, teleported || recentered);
    advanceAshFall(game);
    streamColliders(game);
    game.held = awaitsGround(game) || awaitsSeaIce(game);
    if (command.active && (command.dig || command.place)) {
        if (const auto hit = game.physics.aim(command.direction)) editTerrain(game, frame, *hit, command);
        streamColliders(game);
    }
    prepareClouds(game, frame, recentered);
    const Position footingAtPos = game.physics.feet();
    const terrain::TerrainColumn column = footingColumnAt(game, footingAtPos);
    prepareWater(game, frame, column);
    if (command.active) {
        game.jumpQueued |= command.jump;
        game.accumulator += std::clamp(command.elapsed, 0.0, MaxPhysicsStepSeconds);
        const double scale = std::max(1.0, std::hypot(double(command.x), double(command.z)));
        Position cachedPoint = footingAtPos;
        terrain::TerrainColumn cachedColumn = column;
        const double calendarRate = std::clamp(command.timeRate, 0.0, 1.0);
        while (game.accumulator + 1e-9 >= FixedStep) {
            const Position feet = game.physics.feet();
            const double movedH = std::hypot(feet[0] - cachedPoint[0], feet[2] - cachedPoint[2]);
            if (movedH >= (feet[1] - terrain::solidSurface(cachedColumn) > 16.0 ? 2.0 : 0.20)) {
                cachedColumn = footingColumnAt(game, feet);
                cachedPoint = feet;
            }
            // Sample the incident wave at each fixed step's calendar, even
            // when several water ticks were accrued inside this one frame,
            // without regressing before this frame's starting calendar epoch.
            const double calendarAtStep = std::max(
                calAdv.afterJumpSeconds,
                game.calendar.seconds - std::max(0.0, game.accumulator - FixedStep) * calendarRate);
            move(game, frame, command, scale, footingAt(game, feet, &cachedColumn), calendarAtStep);
        }
        recoverPlayer(game);
        retireDebris(game, frame);
        streamColliders(game);
        if (const auto hit = game.physics.aim(command.direction); hit && hit->terrain) {
            const SurfaceCover tcov = coverAt(game.world.cover, hit->voxel);
            const uint8_t ttherm = tcov.steps ? tcov.thermal : thermalAt(game.world.thermal, hit->voxel);
            frame.target = Target{hit->voxel, materialAt(game.world, hit->voxel), tcov.material, tcov.steps, ttherm};
        }
    } else {
        game.jumpQueued = false;
        game.accumulator = 0;
    }

    frame.eye = game.physics.eye();
    const bool reuseColumn = std::hypot(frame.eye[0] - footingAtPos[0], frame.eye[2] - footingAtPos[2]) < 1e-4;
    const double activeDt = command.active ? std::clamp(command.elapsed, 0.0, MaxPhysicsStepSeconds) : 0.0;
    projectNature(game, frame, recentered, teleported, reuseColumn ? &column : nullptr, activeDt);
    advanceHorizonMesh(game, frame, recentered || teleported || geologyChanged);
    {
        const geometry::Vec3 obsEcef = geometry::localToEcef(game.anchor, frame.eye[0], frame.eye[1], frame.eye[2]);
        const geometry::Vec3 obsDir = geometry::length(obsEcef) > 1e-6
            ? geometry::normalized(obsEcef)
            : game.anchor.up;
        frame.activeGlobalEvents = planet::queryActiveGlobalEvents(game.nature.sphere, obsDir);
    }
    projectGroundFlows(game, frame);
    projectPrimordialLight(game, frame);
    if (command.active && frame.geodynamics.seismicPgaG >= 0.06) {
        if (triggerSeismicRockfall(game, frame, frame.geodynamics.seismicPgaG)) {
            streamColliders(game);
            projectScene(game, frame);
        }
    }
    if (command.active && applyPendingImpactStrikes(game, frame)) {
        streamColliders(game);
        projectScene(game, frame);
    }
    const Bounds view = particleView(frame.eye);
    const Cell pAnchor = chunkBounds(chunkOf(cellAt(frame.eye))).min;
    frame.particleOrigin = {pAnchor.x * double(VoxelSize), pAnchor.y * double(VoxelSize), pAnchor.z * double(VoxelSize)};
    projectWaterParticles(frame.particles, game.water, view, frame.particleOrigin);
    projectSand(frame.particles, game.sand, view, frame.particleOrigin);
    frame.voxelWaveRevision = game.voxelWaves.meshRevision;
    frame.voxelWaveActive = game.voxelWaves.initialized && game.voxelWaves.hasWater;
    frame.voxelWaveBounds = {
        double(game.voxelWaves.originX) * game.voxelWaves.cellEdge,
        double(game.voxelWaves.originX + VoxelWaveGridSide) * game.voxelWaves.cellEdge,
        double(game.voxelWaves.originZ) * game.voxelWaves.cellEdge,
        double(game.voxelWaves.originZ + VoxelWaveGridSide) * game.voxelWaves.cellEdge,
    };
    if (game.voxelWaves.meshRevision != game.lastMeshedWaveRevision) {
        const auto meshStart = std::chrono::steady_clock::now();
        frame.voxelWaveMesh = meshVoxelWaveField(game.voxelWaves);
        game.voxelWaves.lastMeshMs = millisecondsSince(meshStart);
        game.lastMeshedWaveRevision = game.voxelWaves.meshRevision;
    }

    frame.outerWaveActive = game.outerVoxelWaves.initialized && game.outerVoxelWaves.hasWater;
    frame.outerWaveBounds = {
        double(game.outerVoxelWaves.originX) * game.outerVoxelWaves.cellEdge,
        double(game.outerVoxelWaves.originX + VoxelWaveGridSide) * game.outerVoxelWaves.cellEdge,
        double(game.outerVoxelWaves.originZ) * game.outerVoxelWaves.cellEdge,
        double(game.outerVoxelWaves.originZ + VoxelWaveGridSide) * game.outerVoxelWaves.cellEdge,
    };
    const bool outerHoleMoved = (frame.voxelWaveActive != game.lastOuterHoleActive)
        || (frame.voxelWaveActive && (game.voxelWaves.originX != game.lastOuterHoleX
                                      || game.voxelWaves.originZ != game.lastOuterHoleZ));
    if (game.outerVoxelWaves.meshRevision != game.lastMeshedOuterWaveRevision || (frame.outerWaveActive && outerHoleMoved)) {
        if (outerHoleMoved) ++game.outerVoxelWaves.meshRevision;
        const auto meshStart = std::chrono::steady_clock::now();
        const std::array<double, 4> hole{
            frame.voxelWaveBounds[0] + 0.5, frame.voxelWaveBounds[1] - 0.5,
            frame.voxelWaveBounds[2] + 0.5, frame.voxelWaveBounds[3] - 0.5,
        };
        frame.outerWaveMesh = meshVoxelWaveField(game.outerVoxelWaves, frame.voxelWaveActive ? &hole : nullptr);
        game.outerVoxelWaves.lastMeshMs = millisecondsSince(meshStart);
        game.lastMeshedOuterWaveRevision = game.outerVoxelWaves.meshRevision;
        game.lastOuterHoleActive = frame.voxelWaveActive;
        game.lastOuterHoleX = game.voxelWaves.originX;
        game.lastOuterHoleZ = game.voxelWaves.originZ;
    }
    frame.outerWaveRevision = game.outerVoxelWaves.meshRevision;
    frame.waveStepMs = game.voxelWaves.lastStepMs + game.outerVoxelWaves.lastStepMs;
    frame.waveMeshMs = game.voxelWaves.lastMeshMs + game.outerVoxelWaves.lastMeshMs;
    frame.water = game.water.budget;
    frame.waterDepth = waterDepth(game.water, {frame.eye[0], frame.eye[1] - (PlayerEyeHeight - 0.035), frame.eye[2]});
    frame.eyeWaterDepth = waterDepth(game.water, frame.eye);
    const bool standingOnFrozenLake = frame.waterLevel.has_value() && !frame.overOcean
        && frame.waves.freshwaterIceThicknessM >= 0.10
        && (frame.eye[1] - PlayerEyeHeight) >= *frame.waterLevel - 0.55;
    const bool standingOnSeaIce = column.seaIceThicknessM > 0.0
        && (frame.eye[1] - PlayerEyeHeight) >= column.seaIceTopM - double(VoxelSize);
    if (frame.waterLevel.has_value() && !standingOnFrozenLake && !standingOnSeaIce) {
        if (const auto vw = sampleVoxelWaveSurface(game.voxelWaves, frame.eye[0], frame.eye[2])) {
            const double feetY = frame.eye[1] - (PlayerEyeHeight - 0.035);
            if (vw->surfaceY > feetY) {
                const float d = float(vw->surfaceY - feetY);
                frame.waterDepth = frame.waterDepth ? std::max(*frame.waterDepth, d) : d;
            }
            if (vw->surfaceY > frame.eye[1]) {
                const float ed = float(vw->surfaceY - frame.eye[1]);
                frame.eyeWaterDepth = frame.eyeWaterDepth ? std::max(*frame.eyeWaterDepth, ed) : ed;
            }
        }
    }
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

void emitWaveImpulse(Game& game, Position origin, double energyJoules, water::WaveImpulseKind kind) {
    pushWaveImpulse(game.waveImpulses, origin, game.clock, energyJoules, kind);
    game.waves.impulses = game.waveImpulses;
}

std::vector<Edit> takeEdits(Game& game) { return takeEdits(game.edits); }

} // namespace derivean
