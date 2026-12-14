#include "RemapControls.hpp"

#include "../SpatialReadingFixtures.hpp"
#include "RemapAssertions.hpp"
#include "RemapOverhang.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter-refinement/schema/MatterPartitionChange.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-section/schema/SectionPlane.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::remap {
namespace {
using fixtures::checked;
using fixtures::compare;
using fixtures::require;

constexpr world::SpaceBox wholeOverhang{{0, 0, -1.5}, {5, 2, 1.5}};
constexpr world::SpaceBox interfaceCrop{{0, 0, 0}, {5, 2, 0}};
constexpr double sharedArea = 2.25;

struct Contact {
    std::uint32_t owner;
    world::MatterContactPatch patch;
};

std::vector<Contact> collectWall(const world::MatterView& matter) {
    std::vector<Contact> wall;
    for (const auto owner : world::closedCandidates(*matter, interfaceCrop)) {
        const auto reading = checked(world::readMatterContacts(matter, owner, interfaceCrop), "read the overhang wall");
        require(reading.fields == matter->fields && reading.point == owner, "contact carries a stale owner or field");
        for (const auto& patch : reading.patches) {
            wall.push_back({owner, patch});
        }
    }
    return wall;
}

bool oppositeContact(const Contact& contact, const Contact& other) {
    return contact.patch.oppositePoint == other.owner && other.patch.oppositePoint == contact.owner &&
           contact.patch.positionMeters == other.patch.positionMeters &&
           other.patch.outwardUnitNormal == world::scaleVector(contact.patch.outwardUnitNormal, -1);
}

void checkWall(const world::MatterView& matter) {
    const auto wall = collectWall(matter);
    std::array<double, 2> shared{};
    std::array<double, 2> exposed{};
    std::array<world::Vector3Double, 2> firstAreaMoment{};
    for (const auto& contact : wall) {
        const auto& patch = contact.patch;
        const std::size_t side = patch.outwardUnitNormal.coordinateZ > 0 ? 0 : 1;
        const double normalSign = side == 0 ? 1 : -1;
        require(patch.outwardUnitNormal == world::Vector3Double{0, 0, normalSign}, "overhang wall normal changed");
        compare(patch.ownerState.densityKilogramsPerCubicMeter, side == 0 ? 2 : 5, 1e-10,
                "overhang one-sided density (kg/m³)");
        if (patch.oppositePoint) {
            const auto across = std::ranges::find_if(wall, [&](const Contact& other) {
                return oppositeContact(contact, other);
            });
            require(across != wall.end() && patch.oppositeState, "overhang patch has no matching opposite patch");
            compare(across->patch.areaSquareMeters, patch.areaSquareMeters, 0,
                    "same shared patch from both sides (m²)");
            compare(patch.oppositeState->densityKilogramsPerCubicMeter, side == 0 ? 5 : 2, 1e-10,
                    "opposite overhang density (kg/m³)");
            shared[side] += patch.areaSquareMeters;
            firstAreaMoment[side] = world::addVectors(firstAreaMoment[side],
                                                      world::scaleVector(patch.positionMeters, patch.areaSquareMeters));
        } else {
            require(!patch.oppositeState, "exposed overhang carries a fictitious opposite state");
            exposed[side] += patch.areaSquareMeters;
        }
    }
    for (std::size_t side = 0; side < shared.size(); ++side) {
        compare(shared[side], sharedArea, sharedArea * relativeTolerance, "overhang shared face (m²)");
        compare(exposed[side], 1.75, 1.75 * relativeTolerance, "overhang exposed face (m²)");
        compareVector(world::scaleVector(firstAreaMoment[side], 1 / shared[side]), {2, 0.5, 0},
                      {2 * relativeTolerance, relativeTolerance, 0}, "shared area centroid (m)");
    }
}

void checkFullChildFace(const world::MatterView& matter, const world::MatterPartitionChange& change) {
    require(change.childPoints.size() == 2, "the upper overhang must use the two-child split");
    const auto first = change.childPoints[0];
    const auto second = change.childPoints[1];
    const auto& firstCorners = matter->fields->extents[first].cornersMeters;
    const auto& secondCorners = matter->fields->extents[second].cornersMeters;
    std::vector<world::Vector3Double> face;
    for (const auto& corner : firstCorners) {
        if (std::ranges::find(secondCorners, corner) != secondCorners.end()) {
            face.push_back(corner);
        }
    }
    require(face.size() == 3, "the two tetrahedra do not have a full common face");
    const double area = 0.5 * world::computeVectorLength(world::computeCrossProduct(
                                  world::subtractVectors(face[1], face[0]), world::subtractVectors(face[2], face[0])));
    const auto contacts = [&](std::uint32_t owner, std::uint32_t neighbour) {
        const auto reading = checked(world::readMatterContacts(matter, owner, wholeOverhang), "read the child contact");
        auto patch = std::ranges::find(reading.patches, neighbour, &world::MatterContactPatch::oppositePoint);
        require(patch != reading.patches.end() && patch->oppositeState, "the sibling contact was lost");
        compare(patch->areaSquareMeters, area, area * relativeTolerance, "full common face (m²)");
        compare(patch->ownerState.densityKilogramsPerCubicMeter, 5, 5 * relativeTolerance, "sibling density (kg/m³)");
        compare(patch->oppositeState->densityKilogramsPerCubicMeter, 5, 5 * relativeTolerance,
                "opposite sibling density (kg/m³)");
        return Contact{owner, *patch};
    };
    require(oppositeContact(contacts(first, second), contacts(second, first)),
            "full contact does not agree about orientation and centroid");
}
} // namespace

world::MatterView makeOverhang() {
    // At z = 0 the lower triangle has x + 2y <= 4. The upper triangle is shifted by one metre.
    const std::array inputs{
        world::MaterialPointInput{{{{{0, 0, 0}, {4, 0, 0}, {0, 2, 0}, {0, 0, -1.5}}}}, {{0, 4}}, -4, {}},
        world::MaterialPointInput{{{{{1, 0, 0}, {5, 0, 0}, {1, 2, 0}, {1, 0, 1.5}}}}, {{1, 10}}, 16, {}},
    };
    return checked(world::makeMatterView(inputs, 506, {{{-1, -1, -2}, {7, 3, 2}}, 0.5, 8192}), "assemble overhang");
}

void checkOverhangReading(const world::MatterView& matter) {
    checkWall(matter);
    world::SectionPlane plane{{0, 0, 0}, {5, 0, 0}, {0, 2, 0}, false};
    for (const bool positive : {false, true}) {
        plane.positiveNormalSide = positive;
        const auto section = checked(world::readExactSection(matter, plane), "slice the chosen side of the overhang");
        require(section.fields == matter->fields, "overhang section retained stale fields");
        for (const auto& patch : section.patches) {
            const auto components = world::pointComponents(*section.fields, patch.point);
            require(components.size() == 1 && components.front().component == static_cast<std::uint32_t>(positive),
                    "overhang section sampled the wrong one-sided material");
        }
        const auto area =
            std::accumulate(section.patches.begin(), section.patches.end(), 0.0, [](double sum, const auto& patch) {
                return sum + patch.areaSquareMeters;
            });
        compare(area, 4, 4 * relativeTolerance, "overhang one-sided cut area (m²)");
    }
    const auto whole = checked(world::readVolume(matter, wholeOverhang, {}), "read the overhang inventory");
    require(whole.fields == matter->fields && whole.angularMomentum && whole.components.size() == 2 &&
                whole.components[0].component == 0 && whole.components[1].component == 1,
            "overhang stocks changed");
    compare(whole.occupiedCubicMeters, 4, 4 * relativeTolerance, "whole overhang volume (m³)");
    compare(whole.components[0].kilograms, 4, 4 * relativeTolerance, "lower overhang stock (kg)");
    compare(whole.components[1].kilograms, 10, 10 * relativeTolerance, "upper overhang stock (kg)");
    compare(whole.internalEnergyJoules, 12, 20 * relativeTolerance, "signed overhang internal energy (J)");
    compareVector(whole.momentumKilogramMetersPerSecond, {}, {}, "static overhang linear momentum (kg m/s)");
    compareVector(whole.angularMomentum->kilogramMetersSquaredPerSecond, {}, {},
                  "static overhang angular momentum (kg m²/s)");

    const auto tip = checked(world::readAnalyticVolume(matter, {{4, 0, 0}, {5, 2, 1.5}}), "read the overhanging tip");
    require(tip.fields == matter->fields && tip.components.size() == 1 && tip.components.front().component == 1,
            "overhanging tip gained an unrelated component");
    compare(tip.occupiedCubicMeters, 1.0 / 32, relativeTolerance / 32, "overhanging tip support (m³)");
    compare(tip.components.front().kilograms, 5.0 / 32, 5 * relativeTolerance / 32, "overhanging tip (kg)");
    compare(tip.internalEnergyJoules, 0.25, 0.25 * relativeTolerance, "overhanging tip (J)");
    for (const auto& contribution : whole.contributions) {
        require(contribution.point < matter->fields->extents.size() &&
                    matter->fields->momentumKilogramMetersPerSecond[contribution.point] == world::Vector3Double{},
                "remapping homogeneous stationary matter created a local momentum");
    }
}

void checkOverhang() {
    const auto source = makeOverhang();
    constexpr std::array selected{std::uint32_t{1}};
    const auto refined = checked(world::refineMatter(source, selected), "split the upper overhang");
    require(refined.source == source && refined.matter->fields->extents.size() == 3 && refined.changes.size() == 1,
            "upper overhang was not split exactly once");
    checkOverhangReading(source);
    checkOverhangReading(refined.matter);
    checkFullChildFace(refined.matter, refined.changes.front());
    std::puts("remap overhang | both sides share 2.25 m², each side has 1.75 m² exposed");
}
} // namespace derivean::engine::test::spatialAccuracy::remap
