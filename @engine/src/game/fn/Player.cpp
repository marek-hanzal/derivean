// Cohesive player locomotion, swimming, walkable freshwater ice, water-current/vortex drift, wind/storm drag, and collision recovery (358 lines).
#include "volcanism/fn/VolcanicAsh.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "game/type/Player.hpp"
#include "terrain/fn/Terrain.hpp"
#include "weather/constant/Weather.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "tsunami/fn/Tsunami.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "weather/fn/StormSystems.hpp"
#include "water/fn/FreshwaterIce.hpp"
#include "water/fn/WaterFlow.hpp"
#include "water/fn/Waves.hpp"

#include <algorithm>
#include <cmath>

namespace derivean {
namespace {

constexpr float WalkSpeed = 4.6f, SprintSpeed = 7.2f;
constexpr float BoostOnFoot = 2.0f;
constexpr float FlySpeed = 12.0f, BoostFlySpeed = 75.0f;
constexpr double BoostHeight = 1000.0;
constexpr double BoostLimit = 3.5;    // 75 m/s (270 km/h) near surface, up to ~260 m/s (945 km/h) at high altitude
constexpr double FloatDepth = 1.0;
constexpr double FloatRange = 0.4;
constexpr float MaxLift = 1.6f;
constexpr double BedDepth = 1.0;
constexpr double SettledClearance = 10.0;
constexpr double BodySlack = 0.04;
constexpr double StandClearance = 0.02;

bool overlaps(const VoxelWorld& world, Position feet) {
    const double radius = PlayerRadius, reach = radius - BodySlack;
    const double bottom = feet[1] + radius, top = feet[1] + PlayerHeight - radius;
    const Cell min = cellAt({feet[0] - radius, feet[1], feet[2] - radius});
    const Cell max = cellAt({feet[0] + radius, feet[1] + PlayerHeight, feet[2] + radius});
    for (int y = min.y; y <= max.y; ++y)
        for (int z = min.z; z <= max.z; ++z)
            for (int x = min.x; x <= max.x; ++x) {
                const Material m = materialAt(world, {x, y, z});
                if (m == Material::Air || materialInfo(m).matter == Matter::Liquid) continue;
                const double dx = std::max({x * double(VoxelSize) - feet[0], feet[0] - (x + 1) * double(VoxelSize), 0.0});
                const double dz = std::max({z * double(VoxelSize) - feet[2], feet[2] - (z + 1) * double(VoxelSize), 0.0});
                const double dy = std::max({y * double(VoxelSize) - top, bottom - (y + 1) * double(VoxelSize), 0.0});
                if (dx * dx + dy * dy + dz * dz < reach * reach) return true;
            }
    return false;
}

int bodyKnowledge(const VoxelWorld& world, Position feet) {
    const Cell min = chunkOf(cellAt({feet[0] - PlayerRadius, feet[1], feet[2] - PlayerRadius}));
    const Cell max = chunkOf(cellAt({feet[0] + PlayerRadius, feet[1] + PlayerHeight, feet[2] + PlayerRadius}));
    int knowledge = 1;
    for (int y = min.y; y <= max.y; ++y)
        for (int z = min.z; z <= max.z; ++z)
            for (int x = min.x; x <= max.x; ++x) {
                if (known(world, {x, y, z})) continue;
                if (!world.streamed->sky.contains({x, 0, z})) return -1;
                knowledge = 0;
            }
    return knowledge;
}

bool clearOfGround(const Game& game, Position feet) {
    double highest = -1e30;
    int32_t hint = -1;
    for (int dz = -1; dz <= 1; ++dz)
        for (int dx = -1; dx <= 1; ++dx) {
            const double lx = feet[0] + dx * ChunkMeters, lz = feet[2] + dz * ChunkMeters;
            const geometry::Vec3 u = geometry::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * lx + game.anchor.south * lz);
            highest = std::max(highest, terrain::sampleTerrain(planet::planetTerrainContext(game.nature.sphere.planet), u, &hint).ground);
        }
    return feet[1] - highest > SettledClearance;
}

} // namespace

terrain::TerrainColumn footingColumnAt(Game& game, Position point) {
    const geometry::Vec3 u = geometry::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * point[0] + game.anchor.south * point[2]);
    return terrain::sampleTerrain(planet::planetTerrainContext(game.nature.sphere.planet), u, &game.terrainCellHint);
}

Footing footingAt(Game& game, Position point, const terrain::TerrainColumn* cached) {
    Footing footing;
    footing.column = cached ? *cached : footingColumnAt(game, point);
    const terrain::TerrainColumn& col = footing.column;
    footing.ground = col.ground;
    if (col.oceanConnected && col.seaLevel > -50000.0) {
        const double bedDepth = std::max(0.0, col.seaLevel + game.waves.tideHeight - col.ground);
        const water::WaveSample ws = water::sampleWaveField(game.waves, point[0], point[2], bedDepth, true, 0.34, &game.waterFlow);
        const auto& world = game.nature.sphere;
        const auto dir = geometry::normalized(geometry::localToEcef(game.anchor, point[0], 0.0, point[2]));
        const auto tsunami = tsunami::sampleTsunami(world.tsunamis, world.planet.grid.get(), world.planet.ocean,
                                                    world.planet.topography.elevation, dir, bedDepth, world.instant.seconds);
        const double surfaceY = col.seaLevel + ws.height + tsunami.height;
        if (surfaceY > col.ground) {
            footing.water = surfaceY;
            footing.overOcean = true;
            footing.tsunamiVelocity = geometry::ecefVectorToLocal(game.anchor, tsunami.velocity);
        }
    }
    const bool river = col.riverLevel > col.ground && col.riverLevel > col.freshwaterLevel;
    const double inlandLevel = river ? col.riverLevel : col.freshwaterLevel;
    const double depth = inlandLevel - col.ground;
    if (depth > (river ? 0.0 : 0.05)) {
        const auto& sw = game.nature.sphere;
        const geometry::Vec3 u = geometry::normalized(geometry::localToEcef(game.anchor, point[0], inlandLevel, point[2]));
        const auto air = volcanism::sampleVolcanicSpectralAir(sw.air, u, inlandLevel - weather::weatherDatum((sw.planet).climate),
                                                 sw.activeEvents, sw.instant.seconds);
        double meanTempC = air.temperature - 273.15;
        if (sw.planet.grid && sw.planet.climate.temperature.size() == size_t(sw.planet.grid->cells)) {
            const grid::TriangleSample tri = grid::locateTriangle(*sw.planet.grid, u, game.terrainCellHint);
            meanTempC = grid::sampleField(sw.planet.climate.temperature, tri) - 273.15;
        }
        double flowSpd = geometry::length(col.riverVelocity);
        const bool saline = !river && col.marinePool;
        if (!river) {
            const auto flow = water::sampleWaterFlow(game.waterFlow, point[0], point[2], water::WaterMedium::Fresh);
            // Recover open-water speed from the velocity already damped by the ice lid.
            const double lidScale = std::max(0.15, 1.0 - 0.85 * std::clamp(flow.iceCover, 0.0, 1.0));
            flowSpd = flow.valid ? std::hypot(flow.velX, flow.velZ) / lidScale : -1.0;
        }
        const water::FreshwaterIce fIce = water::freshwaterIceState(
            air.temperature - 273.15, meanTempC, river ? 0.0 : col.riverDischarge, depth, saline, flowSpd);
        double surface = inlandLevel;
        if (!river) {
            const auto wave = water::sampleWaveField(game.waves, point[0], point[2], depth, false, 0.0, &game.waterFlow);
            surface += wave.height * (1.0 - fIce.cover);
        }
        if (surface > col.ground && (!footing.water || surface > *footing.water)) {
            footing.water = surface;
            footing.overOcean = false;
            footing.overMarinePool = saline;
            footing.overRiver = river;
            footing.freshwaterIceCover = fIce.cover;
            footing.freshwaterIceThicknessM = fIce.thicknessM;
            footing.walkableIce = fIce.walkable;
        }
    }
    return footing;
}

PlayerMove playerMove(const Game& game, const Command& command, double scale, const Footing& footing) {
    PlayerMove move;
    move.jump = game.jumpQueued;
    const Position feet = game.physics.feet();
    if (game.flying) {
        move.mode = PlayerMove::Mode::Fly;
        const Position look = command.direction;
        const double length = std::hypot(look[0], look[1], look[2]), flat = std::hypot(look[0], look[2]);
        Position thrust{0, double(command.ascend), 0};
        if (length > 1e-6 && flat > 1e-6) {
            const double ahead = (command.x * look[0] + command.z * look[2]) / flat;
            const double across = (command.x * -look[2] + command.z * look[0]) / flat;
            for (int axis = 0; axis < 3; ++axis) thrust[axis] += ahead * look[axis] / length;
            thrust[0] += across * -look[2] / flat;
            thrust[2] += across * look[0] / flat;
        }
        const double height = footing.ground ? std::max(0.0, feet[1] - *footing.ground) : 0.0;
        const double speed = command.boost ? BoostFlySpeed * std::min(BoostLimit, 1 + height / BoostHeight) : FlySpeed;
        const double gain = speed / std::max(1.0, std::hypot(thrust[0], thrust[1], thrust[2]));
        for (int axis = 0; axis < 3; ++axis) move.velocity[size_t(axis)] = float(thrust[axis] * gain);
        return move;
    }

    if (game.held) move.mode = PlayerMove::Mode::Hold;
    const Position wading{feet[0], feet[1] + 0.035, feet[2]};
    double depth = waterDepth(game.water, wading).value_or(0);
    double naturalDepth = 0.0;
    std::optional<VoxelWaveSample> naturalWave;
    const bool aboveWalkableIce = footing.walkableIce && !footing.overOcean && footing.water
        && feet[1] >= *footing.water - 0.55;
    if (aboveWalkableIce) {
        move.iceFloorY = float(*footing.water);
    } else if (footing.ground) {
        const bool aboveBed = feet[1] > *footing.ground - BedDepth;
        const bool openToSea = materialAt(game.world, cellAt({feet[0], feet[1] + PlayerHeight + 0.25, feet[2]})) == Material::Air;
        if (aboveBed || openToSea) {
            if (const auto vw = sampleVoxelWaveSurface(game.voxelWaves, feet[0], feet[2]);
                vw && vw->surfaceY > feet[1] && (!footing.overRiver || !footing.water || vw->surfaceY > *footing.water)) {
                naturalWave = vw;
                naturalDepth = vw->surfaceY - feet[1];
            } else if (footing.water) {
                naturalDepth = std::max(0.0, *footing.water - feet[1]);
            }
            depth = std::max(depth, naturalDepth);
        }
    }
    if (depth > 0.0) {
        move.lift = float(std::clamp((depth - FloatDepth) / FloatRange, 0.0, double(MaxLift)));
    }
    float drag = std::max(0.45f, 1 - 0.45f * float(std::min(depth, 1.4)));
    // Couple 1/16 loose/soft cover & viscous molten rock into foot locomotion resistance and magma buoyancy.
    Cell footCell = cellAt({feet[0], feet[1] - 0.05, feet[2]});
    if (known(game.world, chunkOf(footCell)) && materialAt(game.world, footCell) == Material::Air) {
        footCell = footCell - Cell{0, 1, 0};
    }
    if (known(game.world, chunkOf(footCell))) {
        const SurfaceCover cov = coverAt(game.world.cover, footCell);
        const Material footMat = cov.steps ? cov.material : materialAt(game.world, footCell);
        const float frac = cov.steps ? (float(cov.steps) / float(CoverSteps)) : 1.0f;
        const float poreWet = cov.steps ? coverMoistureFrac(cov)
            : ((waterAt(game.water, footCell) > 0 || game.waterEnv.rainRateMs > 1e-7) ? 0.55f : 0.0f);
        const bool frozenGround = footing.column.temperatureK < 272.15;
        if (material::voxelIsMolten(footMat)) {
            drag = std::min(drag, 0.38f);
            move.lift = std::max(move.lift, 0.85f);
        } else if (footMat == Material::Snow || footMat == Material::VolcanicAsh) {
            const float slushDrag = frozenGround ? 0.0f : (0.10f * poreWet);
            drag *= (1.0f - (0.24f + slushDrag) * frac);
        } else if (footMat == Material::Sand || footMat == Material::Silt) {
            // Damp sand is firmer (capillary cohesion); saturated wet sand & silt drag more heavily;
            // pore ice below freezing hardens wet sand while dry sand stays loose.
            const float sandFactor = (frozenGround && poreWet > 0.15f) ? 0.06f
                : (poreWet <= 0.45f ? (0.14f - 0.05f * (poreWet / 0.45f))
                                    : (0.09f + 0.17f * ((poreWet - 0.45f) / 0.55f)));
            drag *= (1.0f - sandFactor * frac);
        } else if ((footMat == Material::Soil || footMat == Material::Clay || footMat == Material::Moss) && poreWet > 0.15f && !frozenGround) {
            drag *= (1.0f - (0.26f * poreWet) * frac);
        }
    }
    const float speed = (command.sprint ? SprintSpeed : WalkSpeed) * (command.boost ? BoostOnFoot : 1.0f);
    float vy = 0.0f;
    // Full 3D swimming & diving once chest-deep: look down + W or hold C to dive underwater,
    // Space or look up + W to swim back up toward the sunlit surface!
    if (depth > FloatDepth * 0.92 && move.lift > 0.05f) {
        const Position look = command.direction;
        const double lookLen = std::hypot(look[0], look[1], look[2]);
        const double flat = std::hypot(look[0], look[2]);
        double pitchSwim = 0.0;
        if (lookLen > 1e-6 && flat > 1e-6) {
            const double ahead = (command.x * look[0] + command.z * look[2]) / (scale * flat);
            if (ahead > 0.15) pitchSwim = ahead * (look[1] / lookLen);
        }
        const double verticalInput = std::clamp(double(command.ascend) + pitchSwim * 1.15, -1.0, 1.0);
        const bool diving = verticalInput < -0.12 || (depth > 1.55 && verticalInput < 0.12);
        if (diving || std::abs(verticalInput) > 0.12) {
            // Neutral buoyancy underwater so the player glides smoothly to any depth instead of bobbing back up!
            move.lift = 1.0f;
            const float swimVert = float(verticalInput) * (command.sprint ? 4.4f : 3.1f);
            // Gentle natural lung buoyancy (+0.18 m/s) when hovering idle underwater; responsive dive/climb on input.
            vy = std::abs(verticalInput) > 0.12 ? swimVert : 0.18f;
        }
    }
    move.velocity = {float(command.x / scale) * drag * speed, vy, float(command.z / scale) * drag * speed};

    // Physical water current (Gauckler-Manning rivers, tidal races, Ekman drift) and Burgers-Rankine
    // eddy/maelstrom tangential swirl + gentle core suction when wading or swimming in open surface water.
    const bool aboveGround = !footing.ground || feet[1] > *footing.ground - 3.0;
    if (aboveGround && naturalDepth > 0.15 && !game.held) {
        const double submerge = std::clamp(naturalDepth / 1.15, 0.15, 0.88);
        if (naturalWave) {
            move.velocity[0] += float(std::clamp(naturalWave->velX * submerge, -4.5, 4.5));
            move.velocity[2] += float(std::clamp(naturalWave->velZ * submerge, -4.5, 4.5));
        } else if (footing.overRiver) {
            const geometry::Vec3 flow = geometry::ecefVectorToLocal(game.anchor, footing.column.riverVelocity);
            move.velocity[0] += float(std::clamp(flow.x * submerge, -4.5, 4.5));
            move.velocity[2] += float(std::clamp(flow.z * submerge, -4.5, 4.5));
        } else {
            if (footing.overOcean) {
                move.velocity[0] += float(footing.tsunamiVelocity.x);
                move.velocity[2] += float(footing.tsunamiVelocity.z);
            }
            const auto medium = footing.overOcean ? water::WaterMedium::Marine : water::WaterMedium::Fresh;
            const water::WaterFlowSample flow = water::sampleWaterFlow(game.waterFlow, feet[0], feet[2], medium);
            move.velocity[0] += float(std::clamp(flow.velX * submerge, -4.5, 4.5));
            move.velocity[2] += float(std::clamp(flow.velZ * submerge, -4.5, 4.5));
            if (flow.downPull > 0.05 && move.lift > 0.05f) {
                move.velocity[1] -= float(std::clamp(flow.downPull * 0.45 * submerge, 0.0, 1.4));
            }
        }
    }

    // Physical wind, hurricane & tornado vortex forces when NOT flying (flight returns early above, exempting you!).
    // Sheltered underground caves or deep underwater diving shield the player from surface winds.
    const bool exposedAir = aboveGround && depth < 0.85;
    if (exposedAir && !game.held) {
        const StormFrame& st = game.lastStorm;
        const double gust = 1.0 + 0.32 * std::sin(game.clock * 1.9) * std::sin(game.clock * 4.3 + 0.7);
        const double hurrMult = 1.0 + 1.65 * st.hurricaneWind;
        const double wx = game.windX * hurrMult * gust;
        const double wz = game.windZ * hurrMult * gust;
        const double wSpd = std::hypot(wx, wz);
        // Shoes grip calm/light breezes (< 5.2 m/s); gales & hurricanes visibly shove you downwind!
        double driftX = 0.0, driftZ = 0.0, liftAcc = 0.0;
        if (wSpd > 5.2) {
            const double excess = (wSpd - 5.2) / 22.0;
            const double push = std::min(11.5, excess * excess * 18.0 + st.hurricaneWind * 4.2);
            driftX += (wx / wSpd) * push;
            driftZ += (wz / wSpd) * push;
        }
        // Tornado vortex: inward radial suction + violent cyclonic swirl + vertical updraft once funnel touches down!
        const double torGround = st.tornadoStrength * std::clamp((st.tornadoTouchdown - 0.50) / 0.45, 0.0, 1.0)
            * (1.0 - 0.70 * st.tornadoRopeOut);
        if (torGround > 0.08) {
            const double dx = st.tornadoPos[0] - feet[0];
            const double dz = st.tornadoPos[2] - feet[2];
            const double dist = std::hypot(dx, dz);
            const double reach = 340.0;
            if (dist < reach && dist > 1e-3) {
                const double rNorm = 1.0 - dist / reach;
                const double rWall = std::max(st.tornadoRadius * 1.6, 28.0);
                // Rankine vortex radial profile: rises steeply toward funnel wall, remains violent inside core.
                const double swirlProfile = dist >= rWall ? (rWall / dist) : (dist / rWall);
                const double pullProfile = rNorm * rNorm * torGround;
                const double invD = 1.0 / dist;
                const double rx = dx * invD;
                const double rz = dz * invD;
                // Cyclonic tangent matching StormSystems.cpp & TornadoVault visuals (+X=East, +Z=South; DREV-017).
                const double spin = st.vorticity >= 0.0 ? 1.0 : -1.0;
                const auto [tx, tz] = weather::cyclonicTangentLocal(rx, rz, spin);
                const double suction = pullProfile * 15.0 * (dist > rWall * 0.45 ? 1.0 : 0.25);
                const double tangential = std::min(1.0, swirlProfile * 1.35) * rNorm * torGround * 22.0;
                driftX += rx * suction + tx * tangential;
                driftZ += rz * suction + tz * tangential;
                // Vertical updraft inside r < 145 m lifts player cleanly off the ground up to ~175 m AGL.
                const double agl = footing.ground ? std::max(0.0, feet[1] - *footing.ground) : 0.0;
                const double heightCap = std::clamp((185.0 - agl) / 70.0, 0.0, 1.0);
                const double coreUp = std::clamp((145.0 - dist) / 105.0, 0.0, 1.0);
                liftAcc = coreUp * coreUp * torGround * 26.0 * heightCap;
            }
        }
        move.externalDrift = {float(driftX), 0.0f, float(driftZ)};
        move.externalLift = float(liftAcc);
    }
    return move;
}

bool awaitsGround(const Game& game) {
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
    return !settled && !clearOfGround(game, feet);
}

void resolveOverlap(Game& game) {
    Position feet = game.physics.feet();
    if (bodyKnowledge(game.world, feet) != 1 || !overlaps(game.world, feet)) return;
    while (true) {
        feet[1] = (std::floor(feet[1] / VoxelSize) + 1) * VoxelSize + StandClearance;
        const int knowledge = bodyKnowledge(game.world, feet);
        if (knowledge < 0) return;
        if (knowledge == 0) {
            feet[1] = (std::floor(feet[1] / ChunkMeters) + 1) * ChunkMeters - VoxelSize;
            continue;
        }
        if (overlaps(game.world, feet)) continue;
        game.physics.returnPlayer(feet);
        return;
    }
}

} // namespace derivean
