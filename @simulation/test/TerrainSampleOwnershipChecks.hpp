#pragma once

#include "SimulationTestSupport.hpp"
#include "terrain-rift/fn/ResolveRift.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Placement.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean::simulation::test {

inline void checkDisplacedTerrainSample(int& failures) {
    using namespace world;
    constexpr double radiusMeters = 100000.;
    constexpr double edgeMeters = .125;
    const auto grid = buildWorldGrid(3, std::array{99800., 99900., radiusMeters, 100100.}, radiusMeters);
    auto inventory = makeInventory(grid, {{{"rock", 1}, "solid"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    const planet::FaultMarker marker{.direction = {0., 0., 1.},
                                     .normal = {1., 0., 0.},
                                     .response = {.openingMeters = 12., .fractured = true},
                                     .lengthMeters = 96.,
                                     .depthMeters = 80.,
                                     .tensileFailure = true};
    const auto rift = planet::resolveRift(marker, 0, radiusMeters, 105.).value();
    const auto cell = locateSurfaceCell(*grid, marker.direction);
    const auto deep = columnAddress(*grid, grid->transitionIntervals, cell);
    const auto rock = columnAddress(*grid, grid->transitionIntervals + 1, cell);
    const auto exterior = columnAddress(*grid, grid->transitionIntervals + 2, cell);
    const MaterialContribution stock{{"rock", 1}, {makeBalance(1.e12, 2.e12).value(), 0, 0, rock}};
    inventory.surfaceDisplacementsMeters.assign(grid->totalCellCount, -40.);
    inventory.basalDisplacementsMeters.assign(grid->totalCellCount, -45.);
    inventory.terrain = buildTerrain(*grid, inventory.surfaceDisplacementsMeters, {rift});
    if (!inventory.terrain || !assignMaterial(inventory, rock, std::array{stock}) ||
        !assignMaterial(inventory, exterior, {})) {
        requireSimulationCondition(failures, false, "Build the displaced upper stock and its empty exterior");
        return;
    }

    // Removing 80 m³ per reference m² puts the floor at cbrt((R-40)^3 - 3 R² 80) - R.
    // Allow a nanometre for rounding the cube root and subtracting the reference radius.
    const double floorMeters =
        std::cbrt(99960. * 99960. * 99960. - 3. * radiusMeters * radiusMeters * 80.) - radiusMeters;
    requireSimulationNear(failures, "Displaced floor",
                          terrainColumn(*inventory.terrain, marker.direction).surfaceHeightMeters, floorMeters, 1.e-9,
                          "m");
    const auto probe = [&](double heightMeters) {
        return MetricCube{{0., 0., radiusMeters + heightMeters}, rift.frame.axes, edgeMeters};
    };
    constexpr double volume = edgeMeters * edgeMeters * edgeMeters;
    for (double heightMeters : {-110., -100.}) {
        const auto cube = probe(heightMeters);
        const auto sample = sampleMaterial(inventory, {}, cube);
        const auto referenceParts = heightMeters == -110. ? 1u : 2u;
        requireSimulationCondition(
            failures,
            materialAtPoint(inventory, cube.centerMeters).state == MaterialState::Empty && sample &&
                sample->geometry.parts.size() == referenceParts && sample->geometry.parts.front().address == deep,
            "The void crosses the original -100 m radial cut without changing reference addresses");
        if (!sample || sample->shares.size() != 1) {
            requireSimulationCondition(failures, false, "The whole voxel above the displaced floor has one fill");
            continue;
        }
        const auto& share = sample->shares.front();
        requireSimulationCondition(
            failures,
            share.region.state == MaterialState::Empty && share.region.owners.empty() && share.massKilograms == 0. &&
                share.internalEnergyJoules == 0. && !sample->minimumSpecificInternalEnergy &&
                !sample->maximumSpecificInternalEnergy && sample->contacts.empty() && hasPassage(*sample, 0, 4, 5),
            "No rock, energy or obstruction above the displaced floor");
        // Use the same relative closure tolerance as the voxel intersection.
        requireSimulationNear(failures, "Displaced void", share.volumeCubicMeters, volume, 1.e-9 * volume, "m^3");
    }

    const auto floor = sampleMaterial(inventory, {}, probe(floorMeters));
    if (!floor || floor->shares.size() != 2 || floor->contacts.size() != 1) {
        requireSimulationCondition(failures, false, "One floor contact cuts the deeper reference interval");
        return;
    }
    const auto solid = std::ranges::find_if(floor->shares, [](const auto& share) {
        return share.region.state == MaterialState::Single;
    });
    if (solid == floor->shares.end() || solid->region.owners != std::vector{PortionAddress{rock, 0}}) {
        requireSimulationCondition(failures, false, "The lower half of the floor voxel belongs to the upper stock");
        return;
    }
    // A tangent through the centre bisects the voxel. Two nanometres allow
    // for the independent radial inversion and conversion to planet coordinates.
    constexpr double volumeTolerance = 2.e-9 * edgeMeters * edgeMeters;
    const double support = grid->cellAreasSquareMeters[cell] * (99960. * 99960. * 99960. - 99855. * 99855. * 99855.) /
                           (3. * radiusMeters * radiusMeters);
    requireSimulationNear(failures, "Displaced floor rock", solid->volumeCubicMeters, .5 * volume, volumeTolerance,
                          "m^3");
    requireSimulationNear(failures, "Displaced floor mass", solid->massKilograms, .5 * volume * 1.e12 / support,
                          volumeTolerance * 1.e12 / support, "kg");
    requireSimulationNear(failures, "Displaced floor energy", solid->internalEnergyJoules,
                          .5 * volume * 2.e12 / support, volumeTolerance * 2.e12 / support, "J");

    // The opposite panel has no rift. Its moved base sits at -110 m.
    const auto opposite = locateSurfaceCell(*grid, {0., 0., -1.});
    const auto lower = columnAddress(*grid, grid->transitionIntervals, opposite);
    const auto upper = columnAddress(*grid, grid->transitionIntervals + 1, opposite);
    inventory.basalDisplacementsMeters[opposite] = -10.;
    for (const auto& owner : {lower, upper}) {
        auto portion = stock;
        portion.portion.origin = owner;
        requireSimulationCondition(failures, assignMaterial(inventory, owner, std::array{portion}),
                                   "Place both stocks at the distant base");
    }
    auto below = probe(-111.);
    below.centerMeters.coordinateZ *= -1.;
    const auto distant = sampleMaterial(inventory, {}, below);
    requireSimulationCondition(failures,
                               distant && distant->shares.size() == 1 &&
                                   distant->shares.front().region.owners == std::vector{PortionAddress{lower, 0}},
                               "A distant rift cannot replace the stock below the local base");
    auto crossing = probe(-110.);
    crossing.centerMeters.coordinateZ *= -1.;
    const auto boundary = sampleMaterial(inventory, {}, crossing);
    requireSimulationCondition(failures,
                               boundary && boundary->shares.size() == 2 && boundary->contacts.size() == 1 &&
                                   boundary->shares[0].region.owners == std::vector{PortionAddress{lower, 0}} &&
                                   boundary->shares[1].region.owners == std::vector{PortionAddress{upper, 0}},
                               "Keep the spherical contact at the distant displaced base");
}

inline void checkTerrainSampleOwnership(int& failures, const world::MaterialInventory& inventory,
                                        world::VolumeAddress rock, const world::MetricCube& cavity,
                                        const world::MetricCube& rim) {
    using namespace world;
    checkDisplacedTerrainSample(failures);
    const auto patch = [](const MetricCube& cube) {
        return MaterialLayout{cube.centerMeters, cube.axes, {}, {{{}, cube.edgeMeters, {{0}}}}};
    };
    auto fixed = inventory;
    requireSimulationCondition(failures, assignLayout(fixed, rock, patch(cavity)), "Place a rock patch under the roof");
    requireSimulationCondition(failures, !sampleMaterial(fixed, {}, cavity),
                               "An exterior-only sample must not erase the rock layout");
    fixed.terrain.reset();
    const auto ordinary = sampleMaterial(fixed, {}, cavity);
    requireSimulationCondition(failures,
                               ordinary && ordinary->shares.size() == 1 &&
                                   ordinary->shares.front().region.owners == std::vector{PortionAddress{rock, 0}},
                               "The same layout remains measurable without terrain reconstruction");

    auto moving = inventory;
    auto exterior = rock;
    ++exterior.root[2];
    const MaterialContribution portion{{"rock", 1}, {makeBalance(1., 2.).value(), 0, 0, rock}};
    requireSimulationCondition(
        failures, assignPart(moving, {1, 1}, {{portion}, patch(rim), {}}) && moving.partIndex.contains(exterior),
        "Place a moving part above the reference sphere inside the raised lip");
    requireSimulationCondition(failures, !sampleMaterial(moving, {}, rim),
                               "A rock-only sample must not erase a moving part in the exterior");

    auto filled = inventory;
    requireSimulationCondition(
        failures, replaceMaterial(filled, exterior, std::array{portion}) && !sampleMaterial(filled, {}, rim),
        "A raised lip cannot displace an occupied exterior stock");
    auto layered = inventory;
    auto incoming = portion;
    incoming.portion.entrySide = 5;
    incoming.portion.transportedVolumeCubicMeters = 1.;
    requireSimulationCondition(
        failures, replaceMaterial(layered, rock, std::array{portion, incoming}) && !sampleMaterial(layered, {}, cavity),
        "A void cannot erase an incoming stratum in the upper stock");
}

} // namespace derivean::simulation::test
