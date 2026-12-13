#include "hydrostatics/fn/Hydrostatics.hpp"

#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatics/fn/ShellMasses.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <numbers>

namespace derivean::simulation::planet {
namespace {

using gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
constexpr double fullSolidAngleSteradians = 4. * std::numbers::pi;

void accumulateMass(HydrostaticMassCount& total, HydrostaticMassCount increment) {
    const bool carry = __builtin_add_overflow(total.low, increment.low, &total.low);
    total.high += increment.high + carry;
}

double massKilograms(HydrostaticMassCount mass) {
    if (!mass.high && !(mass.low >> 127u)) {
        return world::massKilograms({static_cast<world::QuantityCount>(mass.low)});
    }
    // Project once with @world's ties-to-even rule. The top 127 bits retain at
    // least 64 significant bits here. Their last bit is below the rounding bit
    // and may also record whether any of the discarded 64 bits were nonzero.
    const auto leading = (world::UnsignedCount{mass.high} << 64u) | (mass.low >> 64u);
    const auto significant = leading | (static_cast<std::uint64_t>(mass.low) != 0);
    return std::ldexp(world::massKilograms({static_cast<world::QuantityCount>(significant)}), 64);
}

double gravityMetersPerSecondSquared(double massKilograms, double radiusMeters) {
    return newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms /
           (radiusMeters * radiusMeters);
}

// Seager et al. (2007), section 2, equations (1) and (2). For constant density
// between r and b, integrate the weight of the material above r using
// M(t) = M(r) + 4πρ(t³ - r³)/3. Factoring b - r leaves only positive terms
// and avoids both a division by r at the centre and cancellation near the surface.
double pressurePascals(const HydrostaticShell& shell, double radiusMeters, double localGravityMetersPerSecondSquared) {
    const double thicknessMeters = shell.outerRadiusMeters - radiusMeters;
    const double radiusRatio = radiusMeters / shell.outerRadiusMeters;
    const double columnMassKilogramsPerSquareMeter = shell.referenceDensityKilogramsPerCubicMeter * thicknessMeters;
    const double shellGravityMetersPerSecondSquared =
        fullSolidAngleSteradians / 6. * newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        columnMassKilogramsPerSquareMeter * (1. + 2. * radiusRatio);
    return shell.outerPressurePascals +
           columnMassKilogramsPerSquareMeter *
               (localGravityMetersPerSecondSquared * radiusRatio + shellGravityMetersPerSecondSquared);
}

} // namespace

bool addHydrostaticPlane(const world::WorldGrid& grid, std::uint32_t block, std::uint32_t plane,
                         const world::MaterialBlock& owners, std::span<HydrostaticMassCount> masses) {
    if (owners.ranges.size() != grid.panelWidth * grid.panelWidth) {
        return false;
    }
    for (const auto& range : owners.ranges) {
        if (range.state == world::MaterialState::Unavailable ||
            (range.state == world::MaterialState::Empty) != (range.count == 0)) {
            return false;
        }
    }
    // The cube plus all transition planes fill the first sphere. A committed
    // plane partitions its portions among roots in one radial interval.
    const auto shell =
        block == world::centerBlock || plane < grid.transitionIntervals ? 0u : plane - grid.transitionIntervals + 1;
    if (shell >= masses.size()) {
        return false;
    }
    for (const auto& portion : owners.portions) {
        if (portion.balance.mass <= 0) {
            return false;
        }
        accumulateMass(masses[shell], {static_cast<world::UnsignedCount>(portion.balance.mass)});
    }
    return true;
}

std::optional<HydrostaticProfile> deriveHydrostaticProfile(const world::MaterialInventory& inventory) {
    if (!inventory.grid || !inventory.grid->panelWidth || !inventory.grid->transitionIntervals ||
        inventory.grid->sphericalRadiiMeters.size() < 2 || !inventory.movingParts.empty() ||
        !inventory.surfaceDisplacementsMeters.empty()) {
        return {};
    }
    const auto& grid = *inventory.grid;
    std::vector<HydrostaticMassCount> masses(grid.sphericalRadiiMeters.size());
    for (std::uint32_t block = 0; block <= world::centerBlock; ++block) {
        for (std::uint32_t plane = 0; plane < world::intervalCount(grid, block, 2); ++plane) {
            const auto owners = world::readBlock(inventory, block, plane);
            if (!owners || !addHydrostaticPlane(grid, block, plane, *owners, masses)) {
                return {};
            }
        }
    }
    return integrateHydrostaticShells(grid, masses);
}

std::optional<HydrostaticProfile> integrateHydrostaticShells(const world::WorldGrid& grid,
                                                             std::span<const HydrostaticMassCount> masses) {
    if (masses.empty() || masses.size() != grid.sphericalRadiiMeters.size()) {
        return {};
    }
    HydrostaticProfile profile;
    auto& shells = profile.shells;
    shells.reserve(masses.size());
    HydrostaticMassCount enclosed{};
    double innerRadiusMeters = 0.;
    for (std::size_t index = 0; index < masses.size(); ++index) {
        const double outerRadiusMeters = grid.sphericalRadiiMeters[index];
        const double volumeCubicMeters =
            world::sectorVolumeCubicMeters(fullSolidAngleSteradians, innerRadiusMeters, outerRadiusMeters);
        const double mass = massKilograms(masses[index]);
        if (!(volumeCubicMeters > 0.) || !std::isfinite(volumeCubicMeters) ||
            (outerRadiusMeters > grid.planetRadiusMeters && mass > 0.)) {
            return {};
        }
        accumulateMass(enclosed, masses[index]);
        shells.push_back({outerRadiusMeters, massKilograms(enclosed), 0., mass / volumeCubicMeters});
        innerRadiusMeters = outerRadiusMeters;
    }

    // The free surface has zero pressure. Each shared boundary carries the same
    // enclosed mass and pressure even when its two limiting densities differ.
    for (std::size_t index = shells.size() - 1; index > 0; --index) {
        auto& boundary = shells[index - 1];
        const double gravity =
            gravityMetersPerSecondSquared(boundary.outerEnclosedMassKilograms, boundary.outerRadiusMeters);
        boundary.outerPressurePascals = pressurePascals(shells[index], boundary.outerRadiusMeters, gravity);
    }
    if (!std::isfinite(pressurePascals(shells.front(), 0., 0.))) {
        return {};
    }
    return profile;
}

std::optional<HydrostaticSample> sampleHydrostaticProfile(const HydrostaticProfile& profile, double radiusMeters) {
    const auto& shells = profile.shells;
    if (shells.empty() || !(radiusMeters >= 0. && radiusMeters <= shells.back().outerRadiusMeters)) {
        return {};
    }
    auto shell = std::ranges::upper_bound(shells, radiusMeters, {}, &HydrostaticShell::outerRadiusMeters);
    // Compare the distance itself in metres, as world::sampleVolume does on every ray.
    if (shell != shells.end() &&
        shell->outerRadiusMeters - radiusMeters <= world::projectionRoundoff * shells.back().outerRadiusMeters) {
        radiusMeters = shell->outerRadiusMeters;
        ++shell;
    }
    if (shell == shells.end()) {
        const double mass = shells.back().outerEnclosedMassKilograms;
        return HydrostaticSample{mass, gravityMetersPerSecondSquared(mass, radiusMeters), 0., 0.};
    }

    const double density = shell->referenceDensityKilogramsPerCubicMeter;
    double mass;
    double gravity;
    if (shell == shells.begin()) {
        // The linear form remains finite even when squaring a tiny radius would underflow.
        const double massPerCubicRadius = fullSolidAngleSteradians / 3. * density;
        mass = massPerCubicRadius * radiusMeters * radiusMeters * radiusMeters;
        gravity = newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massPerCubicRadius * radiusMeters;
    } else {
        const auto& inner = *std::prev(shell);
        mass =
            inner.outerEnclosedMassKilograms +
            density * world::sectorVolumeCubicMeters(fullSolidAngleSteradians, inner.outerRadiusMeters, radiusMeters);
        gravity = gravityMetersPerSecondSquared(mass, radiusMeters);
    }
    return HydrostaticSample{mass, gravity, pressurePascals(*shell, radiusMeters, gravity), density};
}

} // namespace derivean::simulation::planet
