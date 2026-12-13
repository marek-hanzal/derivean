#pragma once

#include "SpatialFixture.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-strata/fn/Strata.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::simulation::test::strata {
using namespace spatial;

constexpr VolumeAddress shell{0, {1, 1, 3}};
constexpr VolumeAddress exterior{0, {1, 1, 4}};

inline MaterialContribution arriving(VolumeAddress origin, std::uint8_t side, double volumeCubicMeters) {
    auto entry = portion(origin, 1., 2.);
    entry.portion.entrySide = side;
    entry.portion.entryRadialIndex = side < 4 ? origin.root[2] : 0;
    entry.portion.donorRadialIndex = entry.portion.entryRadialIndex;
    entry.portion.transportedVolumeCubicMeters = volumeCubicMeters;
    return entry;
}

inline bool owns(const MaterialInventory& inventory, VolumeAddress root, Vector3Double position, std::size_t ordinal) {
    const auto region = materialAtPoint(inventory, position);
    return region.state == MaterialState::Single && region.owners == std::vector{PortionAddress{root, ordinal}};
}

inline void checkStack(int& failures) {
    auto inventory = stock();
    // Radii 3, 4, 5 and 6 million metres give shell volumes in the ratio
    // (4³ - 3³) : (5³ - 4³) : (6³ - 5³) = 37 : 61 : 91.
    const auto unit = volumeCubicMeters(*inventory.grid, shell) / 189.;
    const auto portions =
        std::array{portion(shell, 91., 91.), arriving(middle, 4, 61. * unit), arriving(exterior, 4, 37. * unit)};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, shell, portions) &&
                                   splitVolume(*inventory.grid, inventory.partition, shell, Division::Horizontal),
                               "Stack incoming portions in one spherical column");
    const auto layers = materialStrata(materialAt(inventory, shell));
    if (!layers || layers->size() != 3) {
        requireSimulationCondition(failures, false, "Two arrivals and one host have disjoint support");
        return;
    }
    // A few binary64 coordinate intervals allow rounding of the independent
    // surface area, volume division and radius inversion at planetary scale.
    requireSimulationNear(failures, "Outer arrival's inner interface", layers->front().bounds.upper[2], 4.e6, 3.e-9,
                          "m");
    requireSimulationNear(failures, "Older arrival's inner interface", layers->at(1).bounds.upper[2], 5.e6, 3.e-9, "m");
    requireSimulationCondition(failures,
                               owns(inventory, shell, {4.e6 - .01, 0., 0.}, 2) &&
                                   owns(inventory, shell, {layers->front().bounds.upper[2], 0., 0.}, 1) &&
                                   owns(inventory, shell, {5.e6 + .01, 0., 0.}, 0),
                               "The last incoming portion is closest to the entry face, upper side owns the cut");
    const auto probe = probeCube(*inventory.grid, axes.front(), 1.e6, {.edgeMeters = .125, .pitchDegrees = 30.});
    const auto sample = sampleMaterial(inventory, inventory.partition, probe);
    if (!sample || sample->shares.size() != 2 || sample->contacts.size() != 1) {
        requireSimulationCondition(failures, false, "One inclined cap through the older arrival");
        return;
    }
    requireSimulationCondition(failures,
                               sample->geometry.parts.size() == 4 && sample->minimumSpecificInternalEnergy == 1. &&
                                   sample->maximumSpecificInternalEnergy == 2.,
                               "Four private leaves retain one physical cap and both specific energies");
    // On this small tangent patch, the curvature correction to area scales
    // quadratically in edge/radius and fits the ordinary root contact tolerance.
    requireSimulationNear(failures, "Inclined internal cap", areaOf(*sample),
                          1. / (64. * std::cos(std::numbers::pi / 6.)), 2.e-10, "m^2");
    requireSimulationCondition(failures, sample->contacts.front().areaVectorSquareMeters.coordinateX > 0.,
                               "The inner portion's contact points outwards");
}

inline void checkJunction(int& failures) {
    auto inventory = stock();
    constexpr VolumeAddress root{0, {2, 1, 3}};
    // Independent antiderivative of (1 + x² + y²)^(-3/2) on the panel.
    // Allocate the outer shell [4,6] on either side of the tangent x = 1/2.
    const double extent = std::tan(std::numbers::pi / 12.);
    const auto primitive = [extent](double tangent) {
        return std::atan(tangent * extent / std::sqrt(1. + extent * extent + tangent * tangent));
    };
    const auto unit = volumeCubicMeters(*inventory.grid, root) / 189.;
    const double volume = 152. * unit * (primitive(1.) - primitive(.5)) / (primitive(1.) - primitive(extent));
    const auto portions = std::array{portion(root, 1.e12), arriving(shell, 1, volume), arriving(middle, 4, 37. * unit)};
    requireSimulationCondition(failures, assignMaterial(inventory, root, portions), "Radial and angular arrivals");
    const auto normal = normalizeVector({-.5, 1., 0.});
    const auto radial = normalizeVector({1., .5, 0.});
    const MetricCube cube{scaleVector(radial, 4.e6), {normal, axes[2], radial}, .125};
    const auto sample = sampleMaterial(inventory, {}, cube);
    if (!sample || sample->shares.size() != 3 || sample->contacts.size() != 3) {
        requireSimulationCondition(failures, false, "The radial layer touches both sides of the angular cut");
        return;
    }
    for (double offset : {-.01, .01}) {
        const auto point = addVectors(cube.centerMeters, scaleVector(normal, offset));
        requireSimulationCondition(
            failures,
            owns(inventory, root, addVectors(point, scaleVector(radial, -.01)), 2) &&
                owns(inventory, root, addVectors(point, scaleVector(radial, .01)), offset > 0. ? 1 : 0),
            "Point ownership on each side of the three-way contact");
    }
    // One whole cap plus a half-square. The local sagitta is below 1 nm.
    requireSimulationNear(failures, "Three-way contact", areaOf(*sample), 1.5 / 64., 1.e-9, "m^2");
    for (const auto& share : sample->shares) {
        const auto ordinal = share.region.owners.front().ordinal;
        requireSimulationNear(failures, "Partitioned probe", share.volumeCubicMeters, (ordinal == 2 ? .5 : .25) / 512.,
                              1.e-10, "m^3");
    }
}

inline void checkInserts(int& failures) {
    auto inventory = stock();
    const double volume = volumeCubicMeters(*inventory.grid, shell);
    const auto portions =
        std::array{portion(shell, 98.), arriving(exterior, 5, volume * 91. / 189.), portion(middle, 2.)};
    requireSimulationCondition(failures, assignMaterial(inventory, shell, portions), "Layer above an insert");
    auto& layout = inventory.layouts[shell];
    layout.axes = axes;
    layout.background.ordinals = {0};
    layout.supportCubicMeters = {volume - 1. / 512., volume, 1. / 512.};
    const MetricCube cube{{4.e6, 0., 0.}, axes, .125};
    layout.inserts.push_back({cube, {{2}}});
    const auto sample = sampleMaterial(inventory, {}, cube);
    requireSimulationCondition(
        failures,
        strataClearOfInserts(materialAt(inventory, shell)) && owns(inventory, shell, cube.centerMeters, 2) && sample &&
            sample->shares.size() == 1 && sample->shares[0].region.owners == std::vector{PortionAddress{shell, 2}},
        "An insert inside the host keeps its own support");
    if (sample && sample->shares.size() == 1) {
        // The six integrated faces of the cube round separately.
        requireSimulationNear(failures, "Full insert mass", sample->shares.front().massKilograms, 2., 1.e-14, "kg");
    }
    layout.inserts.front().fill.ordinals = {1};
    requireSimulationCondition(failures, !strataClearOfInserts(materialAt(inventory, shell)),
                               "A portion cannot fill an insert and a front simultaneously");
    layout.inserts.front().fill.ordinals = {2};
    layout.inserts.front().cube.centerMeters.coordinateX = 5.e6;
    requireSimulationCondition(failures, !strataClearOfInserts(materialAt(inventory, shell)),
                               "A front cutting through a fixed insert must reject publication");
}

inline void checkUnresolved(int& failures) {
    auto inventory = stock();
    const auto portions = std::array{portion(shell, 1.e12), arriving(exterior, 5, 1.e-10)};
    requireSimulationCondition(failures, assignMaterial(inventory, shell, portions), "Sub-coordinate arrival");
    const auto layers = materialStrata(materialAt(inventory, shell));
    const MetricCube cube{{radius - .25, 0., 0.}, axes, .125};
    const auto sample = sampleMaterial(inventory, {}, cube);
    requireSimulationCondition(
        failures,
        layers && layers->size() == 2 && layers->front().bounds.lower[2] == layers->front().bounds.upper[2] &&
            portionSupportCubicMeters(inventory, {shell, 1}) > 0. && owns(inventory, shell, cube.centerMeters, 0) &&
            sample && sample->shares.size() == 1 && sample->contacts.empty(),
        "A sub-coordinate stock keeps its mass without manufacturing a second surface");
    auto overfull = stock();
    const auto exhausted = std::array{portion(shell), arriving(exterior, 5, volumeCubicMeters(*overfull.grid, shell))};
    requireSimulationCondition(failures,
                               assignMaterial(overfull, shell, exhausted) && !sampleMaterial(overfull, {}, cube) &&
                                   materialAtPoint(overfull, cube.centerMeters).state == MaterialState::Unavailable,
                               "A positive host without space cannot be hidden behind the last arrival");
}

inline void checkVanishingAngularFront(int& failures) {
    auto inventory = stock(4);
    constexpr VolumeAddress lower{0, {1, 1, 4}};
    constexpr VolumeAddress upper{0, {1, 2, 4}};
    const auto volume = volumeCubicMeters(*inventory.grid, upper) * 1.e-23;
    const auto portions = std::array{portion(upper), arriving(lower, 2, volume)};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, lower, std::array{portion(lower)}) &&
                                   assignMaterial(inventory, upper, portions),
                               "Arrival at zero tangent on an even-width panel");
    const auto cube = probeCube(*inventory.grid, panelDirection(0, 1.5, 2., 4), 1.e5, {.edgeMeters = .125});
    const auto sample = sampleMaterial(inventory, {}, cube);
    requireSimulationCondition(failures,
                               sample && sample->shares.size() == 2 && sample->contacts.size() == 1 &&
                                   owns(inventory, upper, cube.centerMeters, 0) &&
                                   portionSupportCubicMeters(inventory, {upper, 1}) == volume,
                               "A sub-coordinate angle cannot hide the contact between the resolved stocks");
    if (sample) {
        requireSimulationNear(failures, "Resolved angular wall", areaOf(*sample), 1. / 64., 1.e-12, "m^2");
    }
}

inline void checkColdFront(int& failures, const std::filesystem::path& path) {
    auto inventory = stock();
    constexpr double shift = .125;
    constexpr double thickness = .03125;
    constexpr double boundary = radius + shift;
    constexpr double cut = boundary - thickness;
    // Independent factored difference of cubes for a 31.25 mm layer.
    const auto column = locateSurfaceCell(*inventory.grid, axes[0]);
    const double angle = inventory.grid->cellAreasSquareMeters[column] / (radius * radius);
    const double incoming = angle * thickness * (boundary * boundary + boundary * cut + cut * cut) / 3.;
    inventory.surfaceDisplacementsMeters.resize(inventory.grid->totalCellCount);
    inventory.surfaceDisplacementsMeters[column] = shift;
    const auto portions = std::array{portion(shell), arriving(exterior, 5, incoming)};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, shell, portions) &&
                                   assignMaterial(inventory, exterior, std::array{portion(exterior)}) &&
                                   splitVolume(*inventory.grid, inventory.partition, exterior, Division::Horizontal),
                               "A thin front underneath a displaced root boundary");
    saveInventory(path, inventory);
    const auto restored = loadInventory(path, inventory.definitions, 1).first;
    const MetricCube cube{{boundary, 0., 0.}, axes, .125};
    evictStoredBlocks(restored);
    const auto sample = sampleMaterial(restored, restored.partition, cube);
    if (!sample || sample->shares.size() != 3 || sample->contacts.size() != 2) {
        requireSimulationCondition(failures, false, "Only the arrival touches the next radial root after eviction");
        return;
    }
    const auto& layer = sample->shares[sample->contacts.front().first];
    requireSimulationCondition(
        failures,
        layer.region.owners == std::vector{PortionAddress{shell, 1}} && owns(restored, shell, {cut - .01, 0., 0.}, 0) &&
            owns(restored, shell, {cut + .01, 0., 0.}, 1) && owns(restored, exterior, {boundary + .01, 0., 0.}, 0) &&
            portionAt(restored, {shell, 1}).origin == exterior,
        "Cold point and volume queries resolve the same layer and preserve its origin");
    // Difference of two projected spherical caps. The curvature correction
    // cancels to first order. Allow 2 nm for binary64 planetary coordinates.
    requireSimulationNear(failures, "Recovered front thickness", layer.volumeCubicMeters * 64., thickness, 2.e-9, "m");
    requireSimulationNear(failures, "No contact through the front", areaOf(*sample), 2. / 64., 2.e-10, "m^2");
}
} // namespace derivean::simulation::test::strata
