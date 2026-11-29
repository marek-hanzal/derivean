// Cohesive real-time game loop & floating-origin ENU world session coordinator (~360 lines).
#include "game/fn/TeleportAim.hpp"
#include "game/type/Game.hpp"
#include "game/type/Player.hpp"
#include "game/type/TerrainEdits.hpp"
#include "game/type/WorldProjection.hpp"
#include "water/fn/CoastalWaves.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace derivean {
namespace {

constexpr double FixedStep = 1.0 / 120.0;
constexpr double RecenterThreshold = 98304.0;   // m horizontal offset (~0.88° arc) before floating-origin ENU anchor shifts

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
    const double splashLevel = game.waves.seaLevel + game.waves.tideHeight;
    const bool hasOcean = game.nature.sphere.planet.surfaceWater > 0.0 && game.waves.seaLevel > -50000.0;
    for (auto& body : game.bodies) {
        const double bottom = game.physics.verticalExtent(body.id).first;
        lowestMoving = std::min(lowestMoving, bottom);
        const double prevBottom = body.prevBottom;
        const bool hadPrev = body.hasPrevBottom;
        body.prevBottom = bottom;
        body.hasPrevBottom = true;
        if (body.suspended || !hadPrev) continue;
        // Require actual downward crossing of a real local water surface with physical impact speed (DREV-051).
        const double impactSpeed = (prevBottom - bottom) / FixedStep;
        if (prevBottom <= splashLevel || bottom > splashLevel || impactSpeed < 0.5) continue;
        const Position pos = game.physics.pose(body.id).position;
        bool hasLocalWater = waterAt(game.water, cellAt({pos[0], splashLevel - 0.5 * VoxelSize, pos[2]})) > 0;
        if (!hasLocalWater && hasOcean) {
            const sim::Vec3 uBody = sim::normalized(sim::localToEcef(game.anchor, pos[0], splashLevel, pos[2]));
            const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(game.nature.sphere.planet, uBody);
            hasLocalWater = col.oceanConnected && col.ground < splashLevel;
        }
        const uint32_t bodyKey = body.id.GetIndexAndSequenceNumber();
        const double energy = 0.5 * double(body.mass) * impactSpeed * impactSpeed;
        if (hasLocalWater && energy >= 20.0 && game.splashedBodies.insert(bodyKey).second) {
            emitWaveImpulse(game, {pos[0], splashLevel, pos[2]}, energy, sim::WaveImpulseKind::Splash);
            for (int f = 0; f < 10 && game.water.foam.size() < 384; ++f) {
                const double ang = double(f) * 0.62831853;
                const double spd = 1.1 + 0.35 * double(f % 3);
                game.water.foam.push_back({
                    {pos[0] + std::cos(ang) * 0.2, splashLevel + 0.08, pos[2] + std::sin(ang) * 0.2},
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
        stepCoastalWaves(game.water, game.world, game.waves, game.physics.eye(), game.coastalCursor);
    }
    stepSand(game.sand, game.world, game.water, FixedStep, game.landed, &game.physics, lowestMoving);
    if (!game.landed.empty()) {
        markTerrainChanged(game, game.landed);
        game.landed.clear();
    }
    game.accumulator -= FixedStep;
    game.clock += FixedStep;
}

void invalidateLoadedFrame(Game& game, Frame& frame) {
    resetStream(game.stream, game.world, game.anchorEpoch);
    for (Cell key : game.visible) frame.unloaded.push_back(key);
    for (Cell key : game.view.water)
        frame.waterMeshes.push_back({key, {key.x * ChunkMeters, key.y * ChunkMeters, key.z * ChunkMeters}, {}});
    game.visible.clear();
    game.dirtyTerrain.clear();
    game.dirtyColliders.clear();
    game.editedTiles.clear();
    game.edits = EditStore{};
    game.water = WaterState{};
    game.lastWaterProjection = 0;
    game.lastCoastalTick = 0;
    game.waveImpulses.clear();
    game.splashedBodies.clear();
    game.sand = SandState{};
    game.view = StreamView{};
    for (const auto& [key, body] : game.terrain) {
        if (!body.IsInvalid()) game.physics.removeBody(body);
    }
    game.terrain.clear();
    game.colliders.pending.clear();
    game.colliders.stale = true;
    game.colliderCenters.clear();
    for (const DebrisBody& body : game.bodies) {
        frame.retired.push_back(body.id.GetIndexAndSequenceNumber());
        game.physics.removeBody(body.id);
    }
    game.bodies.clear();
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

    const sim::Vec3 ecefFeet = sim::localToEcef(game.anchor, feet[0], feet[1], feet[2]);
    const sim::TangentAnchor next = sim::anchorAt(sim::normalized(ecefFeet));
    const sim::Vec3 localFeet = sim::ecefToLocal(next, ecefFeet);

    ensurePlayableFloor(game.world, localFeet.y);
    game.anchor = next;
    ++game.anchorEpoch;
    game.physics.returnPlayer({localFeet.x, localFeet.y, localFeet.z});
    game.spawn = {0.0, localFeet.y, 0.0};
    invalidateLoadedFrame(game, frame);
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
        invalidateLoadedFrame(game, frame);
        recentered = true;
    } else if (command.teleport) {
        game.physics.returnPlayer(*command.teleport);
    } else if (command.active && command.teleportAim) {
        if (const auto dest = resolveAimTeleport(game, command.direction)) {
            teleported = true;
            ensurePlayableFloor(game.world, dest->localFeet[1]);
            if (dest->recenter) {
                game.anchor = sim::anchorAt(dest->sphereDir);
                ++game.anchorEpoch;
                game.spawn = dest->localFeet;
                game.physics.returnPlayer(game.spawn);
                invalidateLoadedFrame(game, frame);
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
        game.nature.publishPlanetSnapshot();
        ++game.anchorEpoch;
        invalidateLoadedFrame(game, frame);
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
