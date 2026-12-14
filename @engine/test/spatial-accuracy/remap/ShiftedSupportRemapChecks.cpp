#include "RemapControls.hpp"

#include "../SpatialReadingFixtures.hpp"
#include "RemapAssertions.hpp"
#include "ShiftedTetrahedra.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter-refinement/schema/MatterRefinementLimits.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <span>
#include <string>

namespace derivean::engine::test::spatialAccuracy::remap {
namespace {
using fixtures::checked;
using fixtures::compare;
using fixtures::require;
using world::MaterialVolume;
using world::Vector3Double;

struct FaceReference {
    Vector3Double position;
    Vector3Double normal;
    double area;
};

std::array<FaceReference, 4> referenceFaces(const MaterialVolume& extent) {
    std::array<FaceReference, 4> faces{};
    const auto& corners = extent.cornersMeters;
    for (std::size_t opposite = 0; opposite < corners.size(); ++opposite) {
        const auto corner = corners[(opposite + 1) % corners.size()];
        const auto crossed =
            world::computeCrossProduct(world::subtractVectors(corners[(opposite + 2) % corners.size()], corner),
                                       world::subtractVectors(corners[(opposite + 3) % corners.size()], corner));
        const double length = world::computeVectorLength(crossed);
        const double sign =
            world::computeDotProduct(crossed, world::subtractVectors(corners[opposite], corner)) > 0 ? -1 : 1;
        faces[opposite] = {corner, world::scaleVector(crossed, sign / length), length / 2};
    }
    return faces;
}

double measuredVolume(const MaterialVolume& extent) {
    const auto& corners = extent.cornersMeters;
    return std::abs(
               world::computeDotProduct(world::subtractVectors(corners[3], corners[0]),
                                        world::computeCrossProduct(world::subtractVectors(corners[1], corners[0]),
                                                                   world::subtractVectors(corners[2], corners[0])))) /
           6;
}

void checkPartition(const world::MatterView& matter, std::span<const std::uint32_t> owners,
                    const world::MaterialPointInput& parent, double parentVolume) {
    const auto faces = referenceFaces(parent.extent);
    const auto& parentComponent = parent.components.front();
    std::array<double, 4> area{};
    std::array<double, 4> sharedArea{};
    double volume = 0;
    double mass = 0;
    for (const auto owner : owners) {
        const auto ownerVolume = measuredVolume(matter->fields->extents.at(owner));
        const auto components = world::pointComponents(*matter->fields, owner);
        require(components.size() == 1 && components.front().component == parentComponent.component,
                "refining the shifted support reassigned a component");
        const auto expectedMass = ownerVolume * parentComponent.kilograms / parentVolume;
        compare(components.front().kilograms, expectedMass, relativeTolerance * expectedMass,
                "shifted support child mass (kg)");
        const auto expectedEnergy = ownerVolume * parent.internalEnergyJoules / parentVolume;
        compare(matter->fields->internalEnergyJoules.at(owner), expectedEnergy,
                relativeTolerance * std::abs(expectedEnergy), "shifted support child internal energy (J)");
        require(matter->fields->momentumKilogramMetersPerSecond.at(owner) == Vector3Double{} &&
                    world::pointFieldGradients(*matter->fields, owner).empty(),
                "the stationary child gained momentum or a field gradient");
        volume += ownerVolume;
        mass += components.front().kilograms;

        const auto contacts = checked(world::readMatterContacts(matter, owner, matter->layout.coverage),
                                      "read the shifted support faces");
        require(contacts.fields == matter->fields, "shifted support contact used stale fields");
        for (const auto& patch : contacts.patches) {
            if (patch.oppositePoint && std::ranges::find(owners, *patch.oppositePoint) != owners.end()) {
                continue;
            }
            const auto face = std::ranges::find_if(faces, [&](const FaceReference& reference) {
                return world::computeDotProduct(reference.normal, patch.outwardUnitNormal) > 1 - relativeTolerance;
            });
            require(face != faces.end(), "shifted support acquired an exterior face with a different normal");
            for (const auto vertex : patch.polygonMeters) {
                compare(world::computeDotProduct(world::subtractVectors(vertex, face->position), face->normal), 0,
                        relativeTolerance, "shifted support contact plane displacement (m)");
            }
            const auto oppositeCorner = static_cast<std::size_t>(face - faces.begin());
            area[oppositeCorner] += patch.areaSquareMeters;
            if (patch.oppositePoint) {
                sharedArea[oppositeCorner] += patch.areaSquareMeters;
            }
        }
    }
    compare(volume, parentVolume, parentVolume * relativeTolerance, "shifted support volume (m³)");
    compare(mass, parentComponent.kilograms, parentComponent.kilograms * relativeTolerance,
            "shifted support mass (kg)");
    for (std::size_t face = 0; face < faces.size(); ++face) {
        compare(area[face], faces[face].area, faces[face].area * relativeTolerance,
                "shifted support exterior area (m²)");
        compare(sharedArea[face], face == 3 ? std::sqrt(3.0) / 2 : 0, face == 3 ? relativeTolerance : 0,
                "shifted support shared area (m²)");
    }
}

void checkMixedReading(const world::MatterView& matter) {
    const auto volume =
        checked(world::readAnalyticVolume(matter, matter->layout.coverage), "read mixed private partition volume");
    require(volume.fields == matter->fields && volume.components.size() == 2 && volume.components[0].component == 0 &&
                volume.components[1].component == 1,
            "mixed partition lost a material or its identity");
    compare(volume.occupiedCubicMeters, 0.5, 0.5 * relativeTolerance, "mixed partition occupied support (m³)");
    compare(volume.components[0].kilograms, 6, 6 * relativeTolerance, "shifted regular stock (kg)");
    compare(volume.components[1].kilograms, 3, 3 * relativeTolerance, "adjacent stock (kg)");
    compare(volume.internalEnergyJoules, -1, 5 * relativeTolerance, "mixed partition signed internal energy (J)");
}
} // namespace

void checkShiftedSupport() {
    // All four vertices belong to a unit cube shifted by (0.1, 0.2, 0.3) m.
    // Rounding the edge midpoint components independently gives incompatible edge parameters.
    const std::array points{world::MaterialPointInput{shiftedRegular, {{0, 6}}, -3, {}},
                            world::MaterialPointInput{adjacentRight, {{1, 3}}, 2, {}}};
    const auto source = checked(world::makeMatterView(points, 507, {{{0, 0, 0}, {2, 2, 2}}, 0.5, 2000}),
                                "assemble a shifted regular support with its right-angled neighbour");
    constexpr std::array regularOwner{std::uint32_t{0}};
    constexpr std::array adjacentOwner{std::uint32_t{1}};
    constexpr std::array selected{adjacentOwner.front(), regularOwner.front()};
    world::MatterRefinementLimits limits;
    limits.maximumResultPoints = 6;
    const auto mixed = checked(world::refineMatter(source, selected, limits), "split the shifted regular support");
    require(mixed.source == source && mixed.matter->fields != source->fields &&
                mixed.matter->fields->extents.size() == 6 && mixed.changes.size() == 2 &&
                mixed.work.childrenValidated == 6,
            "mixed refinement lost the source or produced the wrong owner count");
    const auto& regular = mixed.changes[0];
    const auto& adjacent = mixed.changes[1];
    require(regular.ancestorPoint == regularOwner.front() && regular.childPoints.size() == 4 &&
                adjacent.ancestorPoint == adjacentOwner.front() && adjacent.childPoints.size() == 2,
            "mixed batch did not produce four children for the regular owner and two for the adjacent owner");
    checkPartition(mixed.matter, regular.childPoints, points[0], 1.0 / 3);
    checkPartition(mixed.matter, adjacent.childPoints, points[1], 1.0 / 6);
    checkMixedReading(mixed.matter);

    const auto sourceEntries = source->entries;
    const auto sourceFields = source->fields;
    limits.maximumResultPoints = 5;
    const auto rejected = world::refineMatter(source, selected, limits);
    require(!rejected, "mixed refinement exceeded its five-owner limit");
    require(rejected.error().find("point capacity") != std::string::npos, rejected.error());
    require(source->fields == sourceFields && source->entries == sourceEntries && source->fields->extents.size() == 2 &&
                source->fields->revision == 507,
            "mixed refinement rejection changed the committed view");
    checkPartition(source, regularOwner, points[0], 1.0 / 3);
    checkPartition(source, adjacentOwner, points[1], 1.0 / 6);
    checkMixedReading(source);

    limits.maximumResultPoints = 6;
    const auto retry =
        checked(world::refineMatter(source, selected, limits), "retry the mixed refinement after rejection");
    require(retry.source == source && retry.matter->entries == mixed.matter->entries && retry.changes.size() == 2 &&
                retry.changes[0].childPoints == regular.childPoints &&
                retry.changes[1].childPoints == adjacent.childPoints,
            "retry changed the mixed partition owner map or index");
    checkPartition(retry.matter, retry.changes[0].childPoints, points[0], 1.0 / 3);
    checkPartition(retry.matter, retry.changes[1].childPoints, points[1], 1.0 / 6);
    checkMixedReading(retry.matter);
    std::puts("remap shifted support | four plus two children, 0.5 m³, 9 kg, unchanged exterior and shared faces");
}
} // namespace derivean::engine::test::spatialAccuracy::remap
