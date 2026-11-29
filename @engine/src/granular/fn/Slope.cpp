#include "granular/fn/Slope.hpp"
#include "particles/type/VoxelContact.hpp"

#include <cmath>
#include <numbers>

namespace derivean {
namespace {

constexpr Cell Down{0, -1, 0};
constexpr int Reach = 4;
constexpr std::array<Cell, 8> Sides{{{1,0,0}, {-1,0,0}, {0,0,1}, {0,0,-1},
                                     {1,0,1}, {1,0,-1}, {-1,0,1}, {-1,0,-1}}};

bool clear(const VoxelWorld& world, Cell point) {
    return materialAt(world, point) == Material::Air;
}

bool passage(const VoxelWorld& world, Cell from, Cell side) {
    if (!clear(world, from + side)) return false;
    if (!side.x || !side.z) return true;
    return clear(world, from + Cell{side.x, 0, 0}) && clear(world, from + Cell{0, 0, side.z});
}

double gradient(const VoxelWorld& world, Cell voxel, Cell side) {
    if (!clear(world, voxel + side + Down)) return 0.0;
    const double stride = side.x && side.z ? std::numbers::sqrt2 : 1.0;
    double slope = 0.0;
    for (int run = 1; run <= Reach; ++run) {
        const Cell edge = voxel + side * run;
        if (!passage(world, edge - side, side)) break;
        int drop = 0;
        while (drop <= Reach && clear(world, edge + Down * (1 + drop))) ++drop;
        slope = drop / (run * stride);
    }
    return slope;
}

std::optional<Cell> fallDirection(const VoxelWorld& world, Cell voxel, Material material) {
    if (clear(world, voxel + Down)) return Cell{};
    // The longest clear ray estimates the local slope across staircase steps. A step can only
    // launch into a lower receiving column; this gives relaxation a downhill potential.
    // See docs/credits/landscape.md#voxel-support-and-granular-relaxation.
    const double repose = std::clamp(double(materialInfo(material).angleOfRepose), 5.0, 85.0);
    double best = std::tan(repose * std::numbers::pi / 180.0);
    std::optional<Cell> result;
    const size_t first = CellHash{}(voxel) % Sides.size();
    for (size_t i = 0; i < Sides.size(); ++i) {
        const Cell side = Sides[(first + i) % Sides.size()];
        const double slope = gradient(world, voxel, side);
        if (slope <= best) continue;
        best = slope;
        result = side;
    }
    return result;
}

void enqueueAffected(const VoxelWorld& world, std::vector<Cell>& candidates,
                     std::unordered_set<Cell, CellHash>& pending, Cell changed) {
    const auto add = [&](Cell point) {
        if (materialInfo(materialAt(world, point)).matter == Matter::Granular && pending.insert(point).second)
            candidates.push_back(point);
    };
    add(changed);
    add(changed - Down);
    // Reverse the height and clearance samples of gradient()/passage(). Removing a distant
    // step can steepen the same local ray as removing the first step.
    for (Cell side : Sides) {
        for (int run = 1; run <= Reach; ++run) {
            const Cell source = changed - side * run;
            for (int rise = 0; rise <= Reach + 1; ++rise) add(source - Down * rise);
            if (side.x && side.z) {
                add(source + Cell{side.x, 0, 0});
                add(source + Cell{0, 0, side.z});
            }
        }
    }
}

} // namespace

void releaseSandNear(SandState& sand, VoxelWorld& world, std::vector<Cell>& changed, size_t first) {
    std::vector<Cell> candidates;
    std::unordered_set<Cell, CellHash> pending;
    for (size_t i = first; i < changed.size(); ++i) enqueueAffected(world, candidates, pending, changed[i]);
    for (size_t i = 0; i < candidates.size(); ++i) {
        const Cell point = candidates[i];
        pending.erase(point);
        const Material material = materialAt(world, point);
        if (materialInfo(material).matter != Matter::Granular) continue;
        const auto direction = fallDirection(world, point, material);
        if (!direction || !removeVoxel(world, point)) continue;
        changed.push_back(point);
        enqueueAffected(world, candidates, pending, point);
        constexpr double Launch = 0.35; // m/s, voxel relaxation's visual impulse
        const auto velocity = direction->x && direction->z ? Launch / std::numbers::sqrt2 : Launch;
        sand.grains.push_back({cellCenter(point + *direction), {direction->x * velocity, 0.0, direction->z * velocity}, material});
    }
}

void releaseSand(SandState& sand, VoxelWorld& world, std::vector<Cell>& changed) {
    releaseSandNear(sand, world, changed, 0);
}

} // namespace derivean
