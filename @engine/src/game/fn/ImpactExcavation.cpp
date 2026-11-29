// Cohesive real-time local voxel impact excavation, oblique gouging, ballistic ejecta launch,
// structural collapse integration, and projectile arrest/melt emplacement (~368 lines).
#include "game/fn/ImpactExcavation.hpp"
#include "game/type/TerrainEdits.hpp"
#include "game/type/WorldProjection.hpp"
#include "granular/type/Sand.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "voxel/constant/Materials.hpp"
#include "water/fn/CoastalWaves.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean {
namespace {

uint64_t splitMix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

double randUnit(uint64_t seed) {
    return (double(splitMix(seed) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

double smooth01(double e0, double e1, double x) {
    if (e1 == e0) return x >= e1 ? 1.0 : 0.0;
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

bool solidOrGranular(Material m) {
    const Matter mt = materialInfo(m).matter;
    return mt == Matter::Solid || mt == Matter::Granular;
}

// Finds the topmost solid/granular surface cell in column (cx, cz) near seedY,
// requiring the cell directly above to be loaded and non-solid (never mistaking an unloaded chunk border for sky).
std::optional<int> findSurfaceY(const VoxelWorld& world, int cx, int seedY, int cz) {
    if (!known(world, chunkOf({cx, seedY, cz}))) return std::nullopt;
    for (int y = seedY + 24; y >= seedY - 40; --y) {
        const Cell c{cx, y, cz};
        const Cell above{cx, y + 1, cz};
        if (known(world, chunkOf(c)) && known(world, chunkOf(above))
            && solidOrGranular(materialAt(world, c)) && !solidOrGranular(materialAt(world, above))) {
            return y;
        }
    }
    return std::nullopt;
}

Material meteoriteMaterial(sim::ImpactorKind kind) {
    switch (kind) {
        case sim::ImpactorKind::Iron:  return Material::IronFormation;
        case sim::ImpactorKind::Comet: return Material::Ice;
        case sim::ImpactorKind::Stony:
        default:                       return Material::Peridotite;
    }
}

struct RimCandidate {
    int cx{};
    int cz{};
    int colTop{};
    int rimH{};
    Material mat{Material::Scree};
};

} // namespace

LocalImpactOutcome applyLocalImpactStrike(Game& game, Frame& frame, const sim::ImpactEvent& ev,
                                          std::optional<Position> overrideLocalPos) {
    LocalImpactOutcome out{};
    if (ev.airburstAltM > 0.0 || ev.craterDiameterM <= 0.0) return out;

    Position strikePos{};
    if (overrideLocalPos) {
        strikePos = *overrideLocalPos;
    } else {
        const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(game.nature.sphere.planet, ev.unitDir);
        const sim::Vec3 local = sim::ecefToLocal(game.anchor, ev.unitDir * (sim::PlanetRadius + col.ground));
        const Position eye = game.physics.eye();
        if (std::hypot(local.x - eye[0], local.z - eye[2]) > 88.0) return out;
        strikePos = {local.x, local.y, local.z};
    }

    const Cell centerApprox = cellAt(strikePos);
    const auto surfYOpt = findSurfaceY(game.world, centerApprox.x, centerApprox.y, centerApprox.z);
    if (!surfYOpt) return out;
    const Cell center{centerApprox.x, *surfYOpt, centerApprox.z};

    // Derive horizontal downrange flight axis in local ENU from incoming radiant `ev.entryDir`.
    const sim::Vec3 entryLocal = sim::ecefVectorToLocal(game.anchor, ev.entryDir);
    double fwdX = -entryLocal.x;
    double fwdZ = -entryLocal.z;
    const double fwdLen = std::hypot(fwdX, fwdZ);
    if (fwdLen > 1e-5) {
        fwdX /= fwdLen;
        fwdZ /= fwdLen;
    } else {
        fwdX = 1.0;
        fwdZ = 0.0;
    }
    const double sideX = -fwdZ;
    const double sideZ = fwdX;

    // Clamp local voxel crater extent so excavation stays responsive inside loaded chunks while preserving oblique ratios.
    const double rMeters = std::clamp(0.5 * ev.craterDiameterM, 0.85, 3.6);
    const double ell = std::clamp(ev.ellipticity, 1.0, 2.2);
    const double aM = rMeters * std::sqrt(ell);
    const double bM = rMeters / std::sqrt(ell);
    const double obliq = smooth01(35.0, 10.0, ev.angleDeg);
    const double gougeM = obliq > 0.01 ? std::clamp(ev.gougeLengthM, 0.35 * aM, 1.35 * aM) * obliq : 0.0;
    const double depthM = std::clamp(std::max(0.32 * rMeters, ev.penetrationDepthM * 0.25), 0.375, 2.25);

    const double maxHorizM = std::max(aM * 1.60, aM + gougeM + 0.5);
    const int spanCells = std::clamp(int(std::ceil(maxHorizM * double(VoxelsPerMeter))), 6, 44);
    const int depthCells = std::clamp(int(std::ceil(depthM * double(VoxelsPerMeter))), 3, 22);

    // Center-column brittle-ductile digFloor fast-path (avoids 30k redundant sampleSphereTerrain calls at surface).
    const double cxM = (center.x + 0.5) * double(VoxelSize);
    const double cyM = (center.y + 0.5) * double(VoxelSize);
    const double czM = (center.z + 0.5) * double(VoxelSize);
    const sim::Vec3 cu = sim::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * cxM + game.anchor.south * czM);
    const sim::SphereTerrainColumn ccol = sim::sampleSphereTerrain(game.nature.sphere.planet, cu);
    const bool nearFloor = (ccol.ground - cyM) + depthM + 16.0 >= ccol.digFloor;

    std::vector<Cell> changed;
    changed.reserve(size_t(spanCells * spanCells * 3));
    std::vector<RimCandidate> rimQueue;
    rimQueue.reserve(size_t(spanCells * spanCells));
    Material dominantRock = Material::Basalt;
    int rockVotes = 0;

    // Pass 1: carve elliptical cavity + oblique uprange gouge trench, and collect rim candidates.
    // Rim voxels are placed in Pass 2 ONLY if cavity excavation succeeded (zero orphaned mutations on bedrock/unloaded hits).
    for (int dz = -spanCells; dz <= spanCells; ++dz) {
        for (int dx = -spanCells; dx <= spanCells; ++dx) {
            const double mx = double(dx) * double(VoxelSize);
            const double mz = double(dz) * double(VoxelSize);
            const double xPar = mx * fwdX + mz * fwdZ;   // + downrange, - uprange
            const double xPerp = mx * sideX + mz * sideZ;
            const double rhoEll = std::hypot(xPar / aM, xPerp / bM);
            const double dist = std::hypot(mx, mz);
            const double cosPhi = dist > 1e-6 ? (xPar / dist) : 0.0;
            const double sinPhi = dist > 1e-6 ? (xPerp / dist) : 0.0;

            double gougeDepth = 0.0;
            if (gougeM > 0.15 && xPar < 0.0 && xPar > -(aM + gougeM)) {
                const double along = 1.0 - smooth01(0.65 * aM, aM + gougeM, -xPar);
                const double crossT = xPerp / std::max(0.25, 0.44 * bM);
                gougeDepth = 0.58 * depthM * along * std::exp(-crossT * crossT);
            }

            const double cavityDepth = rhoEll < 1.0 ? depthM * (1.0 - rhoEll * rhoEll) : 0.0;
            const double carveDepth = std::max(cavityDepth, gougeDepth);
            const int cx = center.x + dx;
            const int cz = center.z + dz;
            const auto colTopOpt = findSurfaceY(game.world, cx, center.y, cz);
            if (!colTopOpt) continue;
            const int colTop = *colTopOpt;

            if (carveDepth > double(VoxelSize) * 0.5) {
                double colDigLimitY = -1e18;
                if (nearFloor) {
                    const double lx = (cx + 0.5) * double(VoxelSize);
                    const double lz = (cz + 0.5) * double(VoxelSize);
                    const sim::Vec3 uCol = sim::normalized(game.anchor.up * game.anchor.radius
                                                           + game.anchor.east * lx + game.anchor.south * lz);
                    const sim::SphereTerrainColumn sCol = sim::sampleSphereTerrain(game.nature.sphere.planet, uCol);
                    colDigLimitY = sCol.ground - sCol.digFloor;
                }
                const int dropVoxels = std::min(depthCells, std::max(1, int(std::round(carveDepth * double(VoxelsPerMeter)))));
                for (int k = 0; k < dropVoxels; ++k) {
                    const Cell p{cx, colTop - k, cz};
                    if (!known(game.world, chunkOf(p))) break;
                    if (nearFloor && (p.y + 0.5) * double(VoxelSize) <= colDigLimitY) break;
                    const Material m = materialAt(game.world, p);
                    if (m == Material::Air || m == Material::Bedrock || materialInfo(m).matter == Matter::Liquid) continue;
                    setVoxel(game.world, p, Material::Air);
                    game.excavatedKg += double(materialInfo(m).density) * double(VoxelVolume);
                    changed.push_back(p);
                    ++out.excavatedVoxels;
                    if (materialInfo(m).matter == Matter::Solid && rockVotes < 64) {
                        dominantRock = m;
                        ++rockVotes;
                    }
                }
            } else if (rhoEll >= 1.0 && rhoEll <= 1.55) {
                const double butterfly = std::max(0.15, 1.0 + obliq * (0.45 * (sinPhi * sinPhi - 0.5)
                                                                       + 0.40 * cosPhi
                                                                       - 0.55 * smooth01(-0.35, -0.95, cosPhi)));
                const double rimFrac = (1.0 - smooth01(1.0, 1.55, rhoEll)) * butterfly;
                const int rimH = std::clamp(int(std::round(rimFrac * std::clamp(depthM * 0.35, 0.25, 0.75) * double(VoxelsPerMeter))), 0, 5);
                if (rimH > 0) {
                    const Material rimMat = ((dx ^ dz) & 1) ? Material::Scree : Material::Gravel;
                    rimQueue.push_back({cx, cz, colTop, rimH, rimMat});
                }
            }
        }
    }

    if (out.excavatedVoxels == 0) return out;
    out.struck = true;

    // Pass 2: pile butterfly & downrange-biased structural ejecta rim (water-conserving via displaceWater).
    for (const RimCandidate& rc : rimQueue) {
        for (int k = 1; k <= rc.rimH; ++k) {
            const Cell p{rc.cx, rc.colTop + k, rc.cz};
            if (!known(game.world, chunkOf(p))) break;
            if (materialAt(game.world, p) != Material::Air) break;
            if (game.physics.overlapsMovingVoxel(p) || !displaceWater(game.water, game.world, p)) break;
            setVoxel(game.world, p, rc.mat);
            changed.push_back(p);
            ++out.rimVoxels;
        }
    }

    // 3. Projectile arrest (surviving meteorite core) OR hypervelocity shock-melt floor emplacement.
    const bool arrestedCore = ev.survivingMassKg > 5.0;
    const Material coreMat = meteoriteMaterial(ev.kind);
    const double downShiftM = (0.35 * obliq + 0.15 * (ell - 1.0)) * aM;
    const int coreX = center.x + int(std::round(downShiftM * fwdX * double(VoxelsPerMeter)));
    const int coreZ = center.z + int(std::round(downShiftM * fwdZ * double(VoxelsPerMeter)));
    if (arrestedCore) {
        const double coreVol = ev.survivingMassKg / std::max(500.0, double(materialInfo(coreMat).density));
        const double coreRadM = std::clamp(std::cbrt(coreVol * 0.2387324), 0.125, std::min(0.65, 0.45 * bM));
        const int coreRad = std::clamp(int(std::round(coreRadM * double(VoxelsPerMeter))), 1, 4);
        if (const auto floorYOpt = findSurfaceY(game.world, coreX, center.y, coreZ)) {
            const int floorY = *floorYOpt;
            for (int dy = 0; dy <= coreRad; ++dy) {
                for (int dz = -coreRad; dz <= coreRad; ++dz) {
                    for (int dx = -coreRad; dx <= coreRad; ++dx) {
                        if (dx * dx + dy * dy + dz * dz > coreRad * coreRad) continue;
                        const Cell p{coreX + dx, floorY + 1 + dy, coreZ + dz};
                        if (!known(game.world, chunkOf(p))) continue;
                        if (materialAt(game.world, p) != Material::Air
                            || game.physics.overlapsMovingVoxel(p)
                            || !displaceWater(game.water, game.world, p)) continue;
                        setVoxel(game.world, p, coreMat);
                        changed.push_back(p);
                        ++out.meteoriteVoxels;
                    }
                }
            }
        }
    }
    if (!arrestedCore || ev.surfaceVelocityMs >= 4500.0) {
        // Hypervelocity shock-melted floor veneer (hot Magma for fresh high-v strike, Basalt glass otherwise).
        const Material meltMat = ev.surfaceVelocityMs >= 6000.0 ? Material::Magma : Material::Basalt;
        const int meltSpan = std::clamp(int(std::round(0.45 * bM * double(VoxelsPerMeter))), 1, 8);
        for (int dz = -meltSpan; dz <= meltSpan; ++dz) {
            for (int dx = -meltSpan; dx <= meltSpan; ++dx) {
                if (dx * dx + dz * dz > meltSpan * meltSpan) continue;
                const int mx = center.x + dx;
                const int mz = center.z + dz;
                if (const auto fy = findSurfaceY(game.world, mx, center.y, mz)) {
                    const Cell floorCell{mx, *fy, mz};
                    const Material existing = known(game.world, chunkOf(floorCell)) ? materialAt(game.world, floorCell) : Material::Bedrock;
                    if (existing != Material::Bedrock && !(arrestedCore && existing == coreMat)) {
                        setVoxel(game.world, floorCell, meltMat);
                        changed.push_back(floorCell);
                        ++out.meltVoxels;
                    }
                }
            }
        }
    }

    // 4. Launch ballistic airborne granular ejecta above local column terrain (wind-drifted in stepSand).
    const int grainCount = std::clamp(out.excavatedVoxels / 14, 16, 64);
    for (int i = 0; i < grainCount; ++i) {
        const uint64_t k = ev.id ^ (uint64_t(i) * 0x9e3779b97f4a7c15ULL) ^ 0xE1EC7A01ULL;
        double az = randUnit(k ^ 1ULL) * 2.0 * std::numbers::pi;
        if (obliq > 0.1 && std::cos(az) < -0.35 && randUnit(k ^ 2ULL) < 0.75 * obliq) {
            az = -az + std::numbers::pi * 0.5;
        }
        const double dirX = fwdX * std::cos(az) + sideX * std::sin(az);
        const double dirZ = fwdZ * std::cos(az) + sideZ * std::sin(az);
        const double launchR = rMeters * (0.35 + 0.55 * randUnit(k ^ 3ULL));
        const double px = (center.x + 0.5) * double(VoxelSize) + dirX * launchR;
        const double pz = (center.z + 0.5) * double(VoxelSize) + dirZ * launchR;
        const int colX = int(std::floor(px * double(VoxelsPerMeter)));
        const int colZ = int(std::floor(pz * double(VoxelsPerMeter)));
        const int baseSurfY = findSurfaceY(game.world, colX, center.y, colZ).value_or(center.y);
        const double py = (baseSurfY + 3.0) * double(VoxelSize) + 0.35 * randUnit(k ^ 6ULL);
        const double speed = 4.5 + 8.5 * randUnit(k ^ 4ULL);
        const double elevRad = (38.0 + 18.0 * randUnit(k ^ 5ULL)) * (std::numbers::pi / 180.0);
        const Position vel{
            dirX * speed * std::cos(elevRad),
            speed * std::sin(elevRad),
            dirZ * speed * std::cos(elevRad),
        };
        const Material gm = (i % 3 == 0) ? Material::Sand : ((i % 2 == 0) ? Material::Scree : Material::Gravel);
        launchSandGrain(game.sand, {px, py, pz}, vel, gm);
        ++out.ejectaGrains;
    }

    // 5. Launch Jolt rigid-body rock boulders above local column terrain on ballistic trajectories.
    const int boulderCount = std::clamp(out.excavatedVoxels / 140, 2, 6);
    const MaterialInfo rockInfo = materialInfo(dominantRock);
    for (int i = 0; i < boulderCount; ++i) {
        const uint64_t k = ev.id ^ (uint64_t(i) * 0xbf58476d1ce4e5b9ULL) ^ 0xB001DE4ULL;
        const double az = (randUnit(k ^ 1ULL) - 0.5) * (2.0 * std::numbers::pi * (1.0 - 0.45 * obliq));
        const double dirX = fwdX * std::cos(az) + sideX * std::sin(az);
        const double dirZ = fwdZ * std::cos(az) + sideZ * std::sin(az);
        const int sideLen = (i == 0 && out.excavatedVoxels > 200) ? 2 : 1;
        const Cell origin{0, 0, 0};
        Voxels vox(Bounds{origin, origin + Cell{sideLen, sideLen, sideLen}});
        for (int vy = 0; vy < sideLen; ++vy)
            for (int vz = 0; vz < sideLen; ++vz)
                for (int vx = 0; vx < sideLen; ++vx) vox[{vx, vy, vz}] = dominantRock;
        const float mass = float(double(rockInfo.density) * double(VoxelVolume) * double(sideLen * sideLen * sideLen));
        const VoxelPiece piece{std::move(vox), mass, rockInfo.friction};
        const double launchR = rMeters * (0.45 + 0.35 * randUnit(k ^ 2ULL));
        const double px = (center.x + 0.5) * double(VoxelSize) + dirX * launchR;
        const double pz = (center.z + 0.5) * double(VoxelSize) + dirZ * launchR;
        const int colX = int(std::floor(px * double(VoxelsPerMeter)));
        const int colZ = int(std::floor(pz * double(VoxelsPerMeter)));
        const int baseSurfY = findSurfaceY(game.world, colX, center.y, colZ).value_or(center.y);
        const double py = (baseSurfY + 4.0 + double(sideLen)) * double(VoxelSize);
        const double speed = 5.5 + 7.5 * randUnit(k ^ 3ULL);
        const double elev = (42.0 + 16.0 * randUnit(k ^ 4ULL)) * (std::numbers::pi / 180.0);
        const Position linVel{dirX * speed * std::cos(elev), speed * std::sin(elev), dirZ * speed * std::cos(elev)};
        const Position angVel{(randUnit(k ^ 5ULL) - 0.5) * 6.0, (randUnit(k ^ 6ULL) - 0.5) * 6.0, (randUnit(k ^ 7ULL) - 0.5) * 6.0};
        spawnDebrisPiece(game, frame, piece, Pose{{px, py, pz}, {0.0f, 0.0f, 0.0f, 1.0f}}, linVel, angVel);
        ++out.ejectaBoulders;
    }

    // 6. Release unstable grains and run structural collapse so undercut walls/overhangs detach cleanly.
    releaseSand(game.sand, game.world, changed);
    resolveTerrainRemovals(game, frame, changed, 0);
    const Position impactPos = cellCenter(center);
    frame.impacts.push_back({impactPos, dominantRock, 1.0f, ImpactKind::Collapse});
    if (game.nature.sphere.planet.surfaceWater > 0.0) {
        pushWaveImpulse(game.waveImpulses, impactPos, game.clock, std::min(ev.energyJoules, 1.0e14), sim::WaveImpulseKind::Impact);
        game.waves.impulses = game.waveImpulses;
    }
    return out;
}

bool applyPendingImpactStrikes(Game& game, Frame& frame) {
    const auto& sw = game.nature.sphere;
    if (!game.excavatedImpactStrikes.empty()) {
        std::erase_if(game.excavatedImpactStrikes, [&](uint64_t id) {
            return std::none_of(sw.activeImpacts.begin(), sw.activeImpacts.end(),
                                [id](const sim::ImpactEvent& ev) { return ev.id == id; });
        });
    }
    bool any = false;
    for (const sim::ImpactEvent& ev : sw.activeImpacts) {
        if (ev.airburstAltM > 0.0 || ev.craterDiameterM <= 0.0 || ev.overOcean) continue;
        const double age = sw.instant.seconds - ev.startSeconds;
        if (age < 0.0 || age > 120.0) continue;
        if (game.excavatedImpactStrikes.contains(ev.id)) continue;
        const LocalImpactOutcome res = applyLocalImpactStrike(game, frame, ev);
        if (res.struck) {
            game.excavatedImpactStrikes.insert(ev.id);
            any = true;
        }
    }
    return any;
}

} // namespace derivean
