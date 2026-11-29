#include "water/type/WaterTransfer.hpp"
#include "particles/type/VoxelContact.hpp"
#include "physics/constant/Gravity.hpp"
#include "physics/service/JoltRuntime.hpp"
#include "water/constant/ParcelRoots.hpp"

#include <cmath>

namespace derivean {
namespace {

static_assert(ParcelRoots.size() == WaterUnits + 1);

// A parcel carries at most a cell's water, `amount` 0 to WaterUnits.
double parcelWidth(int amount) {
    return VoxelSize * ParcelRoots[size_t(amount)];
}

bool poolContact(const WaterState& state, Position at, double half) {
    at[1] -= half;
    const Cell cell = cellAt(at);
    const int amount = waterAt(state, cell);
    return amount && at[1] <= (cell.y + amount / double(WaterUnits)) * VoxelSize;
}

void absorb(WaterState& state, WaterParcel& parcel, Cell target) {
    const int amount = std::min(parcel.amount, WaterUnits - waterAt(state, target));
    addWater(state, target, amount);
    state.budget.airborne -= uint64_t(amount);
    parcel.amount -= amount;
}

bool receive(WaterState& state, const VoxelWorld& world, WaterParcel& parcel, Position lastFree) {
    const Cell contact = cellAt(lastFree);
    const Cell below = contact + Cell{0, -1, 0};
    const bool openBelow = materialAt(world, below) == Material::Air;
    if (openBelow) absorb(state, parcel, below);
    absorb(state, parcel, contact);

    // Spill into adjacent capacity without filling a layer above the impact.
    for (Cell direction : Neighbors) {
        if (!parcel.amount) return true;
        if (direction.y) continue;
        if (openBelow && materialAt(world, below + direction) == Material::Air)
            absorb(state, parcel, below + direction);
        if (materialAt(world, contact + direction) == Material::Air)
            absorb(state, parcel, contact + direction);
    }
    return parcel.amount == 0;
}

bool advanceParcel(WaterState& state, const VoxelWorld& world, WaterParcel& parcel,
                   double step, const JoltRuntime* physics, double lowestMoving) {
    const double half = parcelWidth(parcel.amount) / 2;
    if (reachesUnloaded(world, parcel.position, half)) return false;
    const auto clear = recoverFromTerrain(world, parcel.position, half);
    if (!clear) return false;
    const Position from = *clear;
    Position to = from;
    for (int axis = 0; axis < 3; ++axis) to[axis] += parcel.velocity[axis] * step;
    to[1] -= 0.5 * Gravity * step * step;
    parcel.velocity[1] -= Gravity * step;

    const auto moving = physics ? physics->sweepMoving(from, to, half) : std::nullopt;
    const int samples = sweepSamples(from, to);
    Position lastFree = from;
    for (int i = 1; i <= samples; ++i) {
        const double fraction = i / double(samples);
        if (moving && moving->fraction <= fraction) {
            parcel.position = interpolate(from, to, std::max(0.0, moving->fraction - 0.005));
            parcel.velocity = rebound(parcel.velocity, *moving, 0.17);
            if (std::abs(moving->normal[1]) > 0.55) {
                const double side = ((cellAt(from).x ^ cellAt(from).z) & 1) ? 1 : -1;
                parcel.velocity[0] += 0.6 * side;
            }
            for (int axis = 0; axis < 3; ++axis) parcel.position[axis] += moving->normal[axis] * 0.003;
            return false;
        }
        const Position sample = interpolate(from, to, fraction);
        const Contact contact = probeTerrain(world, sample, half);
        const bool solid = contact != Contact::Clear;
        // Ground that is not loaded offers no surface yet; the parcel waits as it is.
        if (contact == Contact::Unloaded) {
            parcel.velocity[1] += Gravity * step;
            return false;
        }
        if (solid || poolContact(state, sample, half)) {
            if (receive(state, world, parcel, lastFree)) {
                if (parcel.velocity[1] < -1.4 && state.foam.size() < 384) {
                    const double up = std::clamp(-parcel.velocity[1] * 0.25 + 0.45, 0.35, 1.8);
                    state.foam.push_back({
                        lastFree,
                        {parcel.velocity[0] * 0.60, up, parcel.velocity[2] * 0.60},
                        0.036f, 0.28, 0.28,
                    });
                }
                return true;
            }
            if (solid) {
                parcel.position = lastFree;
                parcel.velocity = {0, std::max(0.14, -parcel.velocity[1] * 0.12), 0};
                return false;
            }
        }
        lastFree = sample;
    }
    parcel.position = to;
    const double upper = to[1] + half;
    if (!inVoid(world, upper) || upper >= lowestMoving || parcel.velocity[1] >= 0) return false;
    state.budget.airborne -= uint64_t(parcel.amount);
    state.budget.escaped += uint64_t(parcel.amount);
    return true;
}

} // namespace

void moveWaterParcels(WaterState& state, const VoxelWorld& world, double step,
                      const JoltRuntime* physics, double lowestMoving) {
    // Ballistic aerated spray droplets: light air drag + near-g gravity so foam stays coupled to water splashes.
    const double drag = std::exp(-0.55 * step);
    for (auto& foam : state.foam) {
        foam.life -= step;
        foam.position[0] += foam.velocity[0] * step;
        foam.position[1] += foam.velocity[1] * step;
        foam.position[2] += foam.velocity[2] * step;
        foam.velocity[0] *= drag;
        foam.velocity[2] *= drag;
        foam.velocity[1] = (foam.velocity[1] - 8.4 * step) * drag;
    }
    std::erase_if(state.foam, [](const WaterFoam& foam) { return foam.life <= 0; });
    std::erase_if(state.parcels, [&](WaterParcel& parcel) {
        return advanceParcel(state, world, parcel, step, physics, lowestMoving);
    });
}

void projectWaterParticles(ParticleProjection& output, const WaterState& state, Bounds visible, Position origin) {
    for (const auto& parcel : state.parcels) {
        if (!visible.contains(cellAt(parcel.position))) continue;
        appendParticle(output, float(parcel.position[0] - origin[0]), float(parcel.position[1] - origin[1]),
                       float(parcel.position[2] - origin[2]), float(parcelWidth(parcel.amount)), ParticleKind::Water);
    }
    for (const auto& foam : state.foam) {
        if (!visible.contains(cellAt(foam.position))) continue;
        const double frac = std::clamp(foam.life / std::max(0.05, foam.maxLife), 0.0, 1.0);
        // Pop in swiftly, linger as crisp 3D foam cube, then shrink cleanly as bubbles burst.
        const double scale = double(foam.size) * (0.28 + 0.72 * std::sqrt(frac));
        appendParticle(output, float(foam.position[0] - origin[0]), float(foam.position[1] - origin[1]),
                       float(foam.position[2] - origin[2]), float(scale), ParticleKind::Foam);
    }
}

} // namespace derivean
