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
#include <numeric>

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
        total += face.fluxSquareMetersPerSecond * face.widthScale;
    }
    if (!available) {
        return true;
    }
    if (!(total > 0. && std::isfinite(total))) {
        return false;
    }
    double through = 0.;
    QuantityCount previous{};
    for (std::size_t sector = 0; sector < faces.size(); ++sector) {
        through += faces[sector].fluxSquareMetersPerSecond * faces[sector].widthScale;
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

using SectorMass = std::array<QuantityCount, lavaSectors>;

bool spreadRings(const world::Terrain& terrain, const world::TerrainRift& rift, double coolingDepth,
                 SectorMass incoming, LavaPulse& pulse) {
    auto elevations = pulse.receivingHeightMeters;
    double radius = spacing;
    for (std::size_t ring = 0; ring < lavaRings; ++ring, radius *= 2.) {
        const double inner = ring == 0 ? .5 * radius : .75 * radius;
        const double outer = 1.5 * radius;
        const double area = .5 * angle * (outer - inner) * (outer + inner);
        const double massPerMeter = pulse.densityKilogramsPerCubicMeter * area;
        const double width = angle * outer;
        // A drop along a ring can divert the current around a high bank.
        // Freeze the bed for this event. Strictly downhill transverse
        // edges form a directed acyclic graph even at a flat saddle.
        std::array<std::size_t, lavaSectors> order;
        std::iota(order.begin(), order.end(), 0);
        std::ranges::sort(order, std::greater{}, [&](auto sector) {
            return elevations[sector];
        });
        SectorMass onward{};
        std::array<double, lavaSectors> nextBed{};
        bool moving = false;
        for (const auto sector : order) {
            const auto supply = incoming[sector];
            if (!supply) {
                continue;
            }
            const auto station = 1 + ring * lavaSectors + sector;
            const double depth = world::massKilograms({.mass = supply}) / massPerMeter;
            auto& stored = pulse.stationMass[station];
            if (depth <= coolingDepth) {
                stored = supply;
                continue;
            }
            if (ring + 1 == lavaRings) {
                return false;
            }
            const double bed = elevations[sector];
            std::array<LavaFace, 3> faces{{{height(terrain, rift, station + lavaSectors)}}};
            nextBed[sector] = faces.front().receivingHeightMeters;
            std::array<std::size_t, 3> receivers{sector};
            std::size_t count = 1;
            for (const auto neighbor : {(sector + 1) % lavaSectors, (sector + lavaSectors - 1) % lavaSectors}) {
                if (elevations[neighbor] < bed) {
                    receivers[count] = neighbor;
                    faces[count++] = {.receivingHeightMeters = elevations[neighbor] + coolingDepth,
                                      .widthScale = (outer - inner) / width,
                                      .distanceScale = 2. * std::sin(.5 * angle),
                                      .transverse = true};
                }
            }
            auto active = std::span{faces}.first(count);
            const auto residual =
                routeLava(pulse, active, bed + coolingDepth, depth - coolingDepth, radius, width / area);
            if (!residual) {
                return false;
            }
            if (*residual == depth - coolingDepth) {
                stored = supply;
                continue;
            }
            SectorMass shares{};
            if (!storeMass(supply, *residual + coolingDepth, massPerMeter, stored) ||
                !split(supply - stored, active, shares)) {
                return false;
            }
            onward[sector] = shares[0];
            moving |= shares[0] > 0;
            for (std::size_t index = 1; index < count; ++index) {
                incoming[receivers[index]] += shares[index];
            }
        }
        if (!moving) {
            return true;
        }
        // A neighbor that received nothing radially can still be lower.
        for (std::size_t sector = 0; sector < lavaSectors; ++sector) {
            if (!onward[sector]) {
                nextBed[sector] = height(terrain, rift, 1 + (ring + 1) * lavaSectors + sector);
            }
        }
        elevations = nextBed;
        incoming = onward;
    }
    return false;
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
    return spreadRings(terrain, rift, coolingDepthMeters, sent, pulse);
}

} // namespace derivean::simulation::planet
