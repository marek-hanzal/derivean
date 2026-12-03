#include "granular/type/Sand.hpp"
#include "granular/fn/Slope.hpp"
#include "particles/type/VoxelContact.hpp"
#include "physics/constant/Gravity.hpp"
#include "physics/service/JoltRuntime.hpp"

#include <cmath>
#include <optional>

namespace derivean {
namespace {

constexpr float GrainSize = VoxelSize;

constexpr Cell Down{0, -1, 0};
constexpr Cell Up{0, 1, 0};

void dirtyCoverWithBorder(std::vector<Cell>& dirty, Cell cell) {
    const Cell ck = chunkOf(cell);
    dirty.push_back(ck);
    const Cell local = cell - ck * ChunkSide;
    if (local.x == 0) dirty.push_back(ck - Cell{1, 0, 0});
    if (local.x == ChunkSide - 1) dirty.push_back(ck + Cell{1, 0, 0});
    if (local.z == 0) dirty.push_back(ck - Cell{0, 0, 1});
    if (local.z == ChunkSide - 1) dirty.push_back(ck + Cell{0, 0, 1});
}

bool hasBearing(const VoxelWorld& world, Cell site) {
    const Cell below = site + Down;
    if (!known(world, chunkOf(below))) return false;
    const Matter matter = materialInfo(materialAt(world, below)).matter;
    return matter == Matter::Solid || matter == Matter::Granular;
}

std::optional<Position> recoverGrain(const VoxelWorld& world, SandGrain& grain) {
    if (const auto clear = recoverFromTerrain(world, grain.position, GrainSize * 0.5)) return clear;
    // Another grain can voxelize a shared space during the same step. Relocate the buried
    // volume to the first open part of that granular column without crossing a solid roof.
    for (Cell point = cellAt(grain.position); known(world, chunkOf(point)); point = point - Down) {
        const Material material = materialAt(world, point);
        if (material == Material::Air) {
            grain.velocity = {};
            grain.position = cellCenter(point);
            return grain.position;
        }
        if (materialInfo(material).matter != Matter::Granular && material != Material::Leaf) break;
    }
    return std::nullopt;
}

// Resolve a glancing static hit one axis at a time. Side faces dissipate normal motion without
// reversing gravity; the unsupported grain can slide down the wall or clear the edge.
void slide(SandGrain& grain, const VoxelWorld& world, Position lastFree, Position sample) {
    Position safe = lastFree;
    const bool supported = hasBearing(world, cellAt(lastFree));
    const std::array<int, 3> order = supported ? std::array{0, 2, 1} : std::array{1, 0, 2};
    for (int axis : order) {
        auto trial = safe;
        trial[axis] = sample[axis];
        if (probeTerrain(world, trial, GrainSize * 0.5) == Contact::Clear) {
            safe = trial;
        } else if (axis != 1) {
            grain.velocity[axis] *= -0.2;
        } else if (supported) {
            grain.velocity[1] = std::max(0.0, -grain.velocity[1] * 0.2);
        } else {
            const Position center = cellCenter(cellAt(safe));
            trial = {center[0], safe[1], center[2]};
            if (probeTerrain(world, trial, GrainSize * 0.5) == Contact::Clear) {
                safe = trial;
                trial[1] = sample[1];
                if (probeTerrain(world, trial, GrainSize * 0.5) == Contact::Clear) safe = trial;
            }
            grain.velocity[1] = std::min(0.0, grain.velocity[1]);
        }
    }
    grain.position = safe;
}

} // namespace

void scatterSand(SandState& sand, std::span<const Cell> cells, Material material) {
    for (Cell point : cells) sand.grains.push_back({cellCenter(point), {}, material});
}

void launchSandGrain(SandState& sand, Position position, Position velocity, Material material, uint8_t sixteenths,
                     uint8_t moisture, Material secondary, uint8_t secondarySteps, uint8_t thermal) {
    const uint8_t s = std::clamp<uint8_t>(sixteenths, 1, CoverSteps);
    const uint8_t sec = (secondary != Material::Air && secondary != material)
        ? uint8_t(std::min<int>(secondarySteps, int(s) - 1)) : 0;
    const uint8_t moist = (thermal > 0 || material::voxelIsMolten(material)) ? 0 : moisture;
    sand.grains.push_back({position, velocity, material, s, moist, sec > 0 ? secondary : Material::Air, sec, thermal});
}

size_t stepSand(SandState& sand, VoxelWorld& world, WaterState& water, double dt, std::vector<Cell>& landed,
              const JoltRuntime* physics, double lowestMoving, Position wind) {
    const size_t first = landed.size();
    const bool hasWind = std::abs(wind[0]) > 1e-4 || std::abs(wind[2]) > 1e-4;
    // Aerodynamic drag timescale for airborne granular ejecta/sand particles (~2.2 s relaxation toward wind).
    const double windDrag = hasWind ? (1.0 - std::exp(-0.45 * dt)) : 0.0;
    std::erase_if(sand.grains, [&](SandGrain& grain) {
        // A grain whose own ground is not loaded waits where it is; working it free of that
        // unknown would move it by what happens to be loaded.
        if (reachesUnloaded(world, grain.position, GrainSize * 0.5)) return false;
        const auto clear = recoverGrain(world, grain);
        if (!clear) return false;
        const Position from = *clear;
        if (hasWind && !hasBearing(world, cellAt(from))) {
            grain.velocity[0] += (wind[0] - grain.velocity[0]) * windDrag;
            grain.velocity[2] += (wind[2] - grain.velocity[2]) * windDrag;
        }
        Position to = from;
        for (int axis = 0; axis < 3; ++axis) to[axis] += grain.velocity[axis] * dt;
        to[1] -= 0.5 * Gravity * dt * dt;
        grain.velocity[1] -= Gravity * dt;

        const auto moving = physics ? physics->sweepMoving(from, to, GrainSize * 0.5) : std::nullopt;
        Position lastFree = from;
        const int samples = sweepSamples(from, to);
        for (int i = 1; i <= samples; ++i) {
            const double fraction = i / double(samples);
            if (moving && moving->fraction <= fraction) {
                grain.position = interpolate(from, to, std::max(0.0, moving->fraction - 0.005));
                grain.velocity = rebound(grain.velocity, *moving, 0.36);
                if (std::abs(moving->normal[1]) > 0.55)
                    grain.velocity[0] += ((cellAt(from).x ^ cellAt(from).z) & 1) ? 0.46 : -0.46;
                for (int axis = 0; axis < 3; ++axis) grain.position[axis] += moving->normal[axis] * 0.003;
                return false;
            }
            const Position sample = interpolate(from, to, fraction);
            if (const Contact contact = probeTerrain(world, sample, GrainSize * 0.5); contact != Contact::Clear) {
                // Ground that is not loaded offers no surface yet. The grain waits as it is, so
                // where it ends up does not depend on what was loaded when it got here.
                if (contact == Contact::Unloaded) {
                    grain.velocity[1] += Gravity * dt;
                    return false;
                }
                const Cell site = cellAt(lastFree);
                const Position vertical{lastFree[0], sample[1], lastFree[2]};
                const bool floorContact = sample[1] < lastFree[1] && hasBearing(world, site)
                    && probeTerrain(world, vertical, GrainSize * 0.5) == Contact::Solid;
                if (floorContact && materialAt(world, site) == Material::Air &&
                    (!physics || !physics->overlapsMovingVoxel(site)) && displaceWater(water, world, site)) {
                    if (grain.sixteenths < CoverSteps) {
                        const Cell support = site + Down;
                        const Material supportMat = materialAt(world, support);
                        if (!coverSupportedBy(supportMat, grain.material)) {
                            slide(grain, world, lastFree, sample);
                            return false;
                        }
                        const SurfaceCover prev = coverAt(world.cover, support);
                        const SurfaceCover merged = mergeSurfaceCover(
                            prev, grain.material, int(grain.sixteenths), grain.thermal, grain.moisture,
                            grain.secondary, int(grain.secondarySteps));
                        if (int(merged.steps) >= CoverSteps) {
                            SurfaceCover promoted{};
                            const SurfaceCover remCover = stripSurfaceCover(merged, CoverSteps, promoted);
                            setCover(world.cover, support, {});
                            setVoxel(world, site, promoted.material);
                            const Cell aboveSite = site + Up;
                            if (remCover.steps > 0 && coverSupportedBy(promoted.material, remCover.material)
                                && known(world, chunkOf(aboveSite))
                                && materialAt(world, aboveSite) == Material::Air && waterAt(water, aboveSite) == 0) {
                                setCover(world.cover, site, remCover);
                            }
                            landed.push_back(site);
                            dirtyCoverWithBorder(sand.dirtyCoverChunks, support);
                            dirtyCoverWithBorder(sand.dirtyCoverChunks, site);
                        } else {
                            setCover(world.cover, support, merged);
                            dirtyCoverWithBorder(sand.dirtyCoverChunks, support);
                        }
                        ++sand.deposited;
                        return true;
                    }
                    setVoxel(world, site, grain.material);
                    landed.push_back(site);
                    ++sand.deposited;
                    return true;
                }
                slide(grain, world, lastFree, sample);
                return false;
            }
            lastFree = sample;
        }

        grain.position = to;
        const double upper = to[1] + GrainSize * 0.5;
        if (grain.velocity[1] >= 0 || !inVoid(world, upper) || upper >= lowestMoving) return false;
        ++sand.escaped;
        return true;
    });
    const size_t firstRemoval = landed.size();
    if (firstRemoval > first) releaseSandNear(sand, world, landed, first);
    return firstRemoval;
}

void projectSand(ParticleProjection& output, const SandState& sand, Bounds visible, Position origin) {
    for (const auto& grain : sand.grains) {
        if (!visible.contains(cellAt(grain.position))) continue;
        const float size = grain.sixteenths < CoverSteps
            ? GrainSize * (0.28f + 0.45f * float(grain.sixteenths) / float(CoverSteps))
            : GrainSize;
        ParticleKind kind = ParticleKind::Sand;
        if (grain.material == Material::Snow) kind = ParticleKind::Snow;
        else if (grain.material == Material::VolcanicAsh) kind = ParticleKind::Ash;
        else if (material::voxelIsMolten(grain.material)) kind = ParticleKind::Lava;
        else if (grain.material == Material::Soil || grain.material == Material::Clay
                 || grain.material == Material::Silt || grain.material == Material::Moss) kind = ParticleKind::Soil;
        appendParticle(output, float(grain.position[0] - origin[0]), float(grain.position[1] - origin[1]),
                       float(grain.position[2] - origin[2]), size, kind);
    }
}

} // namespace derivean
