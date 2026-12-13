#include "lava-routing/fn/SpreadLava.hpp"

#include "lava-routing/fn/RouteLava.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-lava/fn/LavaChannel.hpp"
#include "world-lava/fn/LavaRelief.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/RiftSection.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planet {
namespace {

using world::lavaRings;
using world::lavaSectors;
using world::QuantityCount;
constexpr double angle = 2. * std::numbers::pi / lavaSectors;
constexpr double spacing = world::firstLavaRadiusMeters;

double height(const world::Terrain& terrain, const world::TerrainRift& rift, std::size_t station) {
    const auto location = world::lavaLobe(rift.frame, terrain.radiusMeters, station, 1.);
    return world::terrainColumn(terrain, location.direction).surfaceHeightMeters;
}

// Each face owns a disjoint interval of the original request. Round
// cumulative shares so no positive or negative residual can be lost.
bool split(QuantityCount available, std::span<const LavaFace> faces, std::array<QuantityCount, lavaSectors>& amounts) {
    double total = 0.;
    for (const auto& face : faces) {
        total += face.fluxSquareMetersPerSecond;
    }
    if (!available) {
        return true;
    }
    if (!(total > 0. && std::isfinite(total))) {
        return false;
    }
    double through = 0.;
    QuantityCount previous{};
    for (std::size_t sector = 0; sector < lavaSectors; ++sector) {
        through += faces[sector].fluxSquareMetersPerSecond;
        QuantityCount cumulative = available;
        if (through < total &&
            !world::quantizeMass(world::massKilograms({.mass = available}) * (through / total), cumulative)) {
            return false;
        }
        cumulative = std::clamp(cumulative, previous, available);
        amounts[sector] = cumulative - previous;
        previous = cumulative;
    }
    return previous == available;
}

bool storeMass(QuantityCount incoming, double depth, double massPerMeter, QuantityCount& stored) {
    if (!world::quantizeMass(depth * massPerMeter, stored) || stored < 0) {
        return false;
    }
    stored = std::min(incoming, stored);
    return true;
}

bool spreadSector(const world::Terrain& terrain, const world::TerrainRift& rift, std::size_t sector,
                  double coolingDepth, QuantityCount incoming, LavaPulse& pulse) {
    double bed = pulse.receivingHeightMeters[sector];
    double radius = spacing;
    for (std::size_t ring = 0; ring < lavaRings && incoming > 0; ++ring, radius *= 2.) {
        const auto station = 1 + ring * lavaSectors + sector;
        const double inner = ring == 0 ? .5 * radius : .75 * radius;
        const double outer = 1.5 * radius;
        const double area = .5 * angle * (outer - inner) * (outer + inner);
        const double massPerMeter = pulse.densityKilogramsPerCubicMeter * area;
        const double depth = world::massKilograms({.mass = incoming}) / massPerMeter;
        auto& stored = pulse.stationMass[station];
        if (depth <= coolingDepth) {
            stored = incoming;
            return true;
        }
        if (ring + 1 == lavaRings) {
            return false;
        }
        LavaFace face{height(terrain, rift, station + lavaSectors)};
        const auto residual =
            routeLava(pulse, {&face, 1}, bed + coolingDepth, depth - coolingDepth, radius, angle * outer / area);
        if (!residual) {
            return false;
        }
        if (face.fluxSquareMetersPerSecond == 0.) {
            stored = incoming;
            return true;
        }
        if (!storeMass(incoming, *residual + coolingDepth, massPerMeter, stored)) {
            return false;
        }
        incoming -= stored;
        bed = face.receivingHeightMeters;
    }
    return !incoming;
}

} // namespace

bool spreadLava(const world::Terrain& terrain, const world::TerrainRift& rift, LavaPulse& pulse,
                double coolingDepthMeters) {
    const auto supply = pulse.delivered.mass - pulse.floorMass - pulse.roofMass;
    if (supply < 0 || !(coolingDepthMeters > 0. && std::isfinite(coolingDepthMeters))) {
        return false;
    }
    const double area = std::numbers::pi * .25 * spacing * spacing;
    const double massPerMeter = pulse.densityKilogramsPerCubicMeter * area;
    const double depth = world::massKilograms({.mass = supply}) / massPerMeter;
    const double reference = terrain.radiusMeters;
    const double base = world::equivalentHeightMeters(reference, pulse.outletHeightMeters) - rift.lava.fillMeters +
                        rift.overlapMeters + std::abs(rift.halfStepMeters);
    const double spill =
        world::radialHeightMeters(reference, base + world::riftLipMeters(rift, rift.halfStepMeters > 0. ? -1. : 1.));
    std::array<LavaFace, lavaSectors> faces{};
    for (std::size_t sector = 0; sector < lavaSectors; ++sector) {
        const double receiving = height(terrain, rift, 1 + sector);
        pulse.receivingHeightMeters[sector] = receiving;
        // The two along-strike routes avoid the lips. Across strike a
        // flow must also clear the bank on its side of the opening.
        const bool along = sector == lavaSectors / 4 || sector == 3 * lavaSectors / 4;
        const double side = sector < lavaSectors / 4 || sector > 3 * lavaSectors / 4 ? 1. : -1.;
        const double barrier = world::radialHeightMeters(reference, base + world::riftLipMeters(rift, side));
        faces[sector].receivingHeightMeters = along ? receiving : std::max(receiving, barrier);
    }
    auto& stored = pulse.stationMass.front();
    if (depth <= coolingDepthMeters) {
        stored = supply;
        return true;
    }
    const auto residual = routeLava(pulse, faces, spill + coolingDepthMeters, depth - coolingDepthMeters, spacing,
                                    .5 * angle * spacing / area);
    if (!residual) {
        return false;
    }
    pulse.flowingDepthMeters = *residual;
    for (std::size_t sector = 0; sector < lavaSectors; ++sector) {
        pulse.speedMetersPerSecond[sector] = faces[sector].velocityMetersPerSecond;
    }
    if (*residual == depth - coolingDepthMeters) {
        stored = supply;
        return true;
    }
    if (!storeMass(supply, coolingDepthMeters + *residual, massPerMeter, stored)) {
        return false;
    }
    std::array<QuantityCount, lavaSectors> sent{};
    if (!split(supply - stored, faces, sent)) {
        return false;
    }
    for (std::size_t sector = 0; sector < lavaSectors; ++sector) {
        if (!spreadSector(terrain, rift, sector, coolingDepthMeters, sent[sector], pulse)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
