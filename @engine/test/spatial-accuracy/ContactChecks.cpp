#include "ContactChecks.hpp"
#include "ContactSectionChecks.hpp"
#include "ThinContactChecks.hpp"

#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter-contact/schema/MatterContactReading.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-section/fn/ReadSectionTrace.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "surface-ray/fn/ReadSurfaceTraceRay.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <format>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using world::MaterialFieldQuantity;

void require(bool condition, std::string_view reason) {
    if (!condition) {
        throw std::runtime_error(std::string(reason));
    }
}

void requireValue(double actual, double expected, std::string_view quantity) {
    if (actual != expected) {
        throw std::runtime_error(std::format("{} = {:.17g}, expected {:.17g}", quantity, actual, expected));
    }
}

world::MaterialPointInput makeBody(world::Vector3Double origin, double sideMeters, double heightMeters,
                                   world::Vector3Double densityGradient, double massKilograms) {
    constexpr std::uint32_t component = 1;
    return {
        {{origin, addVectors(origin, {sideMeters, 0, 0}), addVectors(origin, {0, sideMeters, 0}),
          addVectors(origin, {0, 0, heightMeters})}},
        {{component, massKilograms}},
        0,
        {},
        {{MaterialFieldQuantity::componentMass, component, densityGradient}},
    };
}

world::MatterView assembleContact(world::Vector3Double origin, double upperHeightMeters, bool continuous = false) {
    const auto upper = world::Vector3Double{origin.coordinateX, origin.coordinateY, upperHeightMeters};
    // The lower tetrahedron has volume 1 m³, the upper 1/4 m³. Their x and y centroids
    // are 1/2 m and 1/4 m from their common corner, respectively.
    const std::array volumes{makeBody(origin, 2, -1.5, {1, 0, 0}, continuous ? 2.5 : 2),
                             makeBody(upper, 1, 1.5,
                                      continuous ? world::Vector3Double{1, 0, 0} : world::Vector3Double{0, -2, 0},
                                      continuous ? 0.5625 : 1.25)};
    auto view = world::makeMatterView(volumes, 41,
                                      {{addVectors(origin, {-4, -4, -4}), addVectors(origin, {4, 4, 4})}, 0.5, 6000});
    if (!view) {
        throw std::runtime_error(view.error());
    }
    return *view;
}

world::SpaceBox wallCrop(world::Vector3Double origin) {
    return {origin, addVectors(origin, {2, 2, 0})};
}

const world::MatterContactPatch& sharedPatch(const world::MatterContactReading& reading, std::uint32_t other) {
    const auto position = std::ranges::find(reading.patches, other, &world::MatterContactPatch::oppositePoint);
    require(position != reading.patches.end(), "missing positive shared contact");
    require(std::ranges::count_if(reading.patches,
                                  [](const auto& patch) {
                                      return patch.oppositePoint.has_value();
                                  }) == 1,
            "the overlap must have exactly one shared patch");
    return *position;
}

double exposedArea(const world::MatterContactReading& reading) {
    double area = 0;
    for (const auto& patch : reading.patches) {
        if (!patch.oppositePoint) {
            require(!patch.oppositeState, "a vacuum patch unexpectedly carries an opposite state");
            area += patch.areaSquareMeters;
        }
    }
    return area;
}

void checkPartialContact(const world::MatterView& view, world::Vector3Double origin) {
    const auto crop = wallCrop(origin);
    const auto lower = world::readMatterContacts(view, 0, crop);
    const auto upper = world::readMatterContacts(view, 1, crop);
    require(lower && upper, "contact query failed");
    require(lower->fields == view->fields && upper->fields == view->fields && lower->fields->revision == 41,
            "the contact lost its committed field identity");
    const auto& lowerPatch = sharedPatch(*lower, 1);
    const auto& upperPatch = sharedPatch(*upper, 0);
    requireValue(lowerPatch.areaSquareMeters, 0.5, "lower contact [m²]");
    requireValue(upperPatch.areaSquareMeters, 0.5, "upper contact [m²]");
    requireValue(exposedArea(*lower), 1.5, "uncovered lower wall [m²]");
    requireValue(exposedArea(*upper), 0, "uncovered upper wall [m²]");
    require(lowerPatch.outwardUnitNormal == world::Vector3Double{0, 0, 1} &&
                upperPatch.outwardUnitNormal == world::Vector3Double{0, 0, -1},
            "opposite sides must give opposing outward unit normals");
    require(lowerPatch.positionMeters == upperPatch.positionMeters &&
                lowerPatch.positionMeters == addVectors(origin, {1.0 / 3, 1.0 / 3, 0}),
            "opposite sides must give the same geometric centroid");
    require(lowerPatch.oppositeState && upperPatch.oppositeState, "occupied sides require both material states");
    requireValue(lowerPatch.ownerState.densityKilogramsPerCubicMeter, 11.0 / 6, "lower centroid [kg/m³]");
    requireValue(upperPatch.ownerState.densityKilogramsPerCubicMeter, 29.0 / 6, "upper centroid [kg/m³]");
    requireValue(lowerPatch.oppositeState->densityKilogramsPerCubicMeter, 29.0 / 6, "opposite of lower [kg/m³]");
    requireValue(upperPatch.oppositeState->densityKilogramsPerCubicMeter, 11.0 / 6, "opposite of upper [kg/m³]");
    const auto interior = world::readMatterContacts(
        view, 0, {addVectors(origin, {0.25, 0.25, -0.5}), addVectors(origin, {0.375, 0.375, -0.25})});
    require(interior && interior->patches.empty(), "an interior crop created a fictitious boundary");
    const auto cropped =
        world::readMatterContacts(view, 0, {addVectors(origin, {0.25, 0.25, 0}), addVectors(origin, {0.75, 0.75, 0})});
    require(cropped.has_value(), "crop across the overlap failed");
    requireValue(sharedPatch(*cropped, 1).areaSquareMeters, 0.125, "cropped shared face [m²]");
    requireValue(exposedArea(*cropped), 0.125, "cropped exposed face [m²]");
}

void checkSectionAndRay(const world::MatterView& view, world::Vector3Double origin) {
    world::SectionPlane plane{origin, {2, 0, 0}, {0, 2, 0}, true};
    for (const bool positive : {true, false}) {
        plane.positiveNormalSide = positive;
        const auto section = world::readExactSection(view, plane);
        require(section && section->fields == view->fields && section->patches.size() == 1,
                "affine section must select just the requested side of the common plane");
        require(section->patches[0].point == static_cast<std::uint32_t>(positive), "section selected the wrong owner");
        requireValue(section->patches[0].areaSquareMeters, positive ? 0.5 : 2, "one-sided cut [m²]");
        const auto material = world::readSectionTrace(*section, 0, {0.125, 0.125});
        require(material.has_value(), "unable to sample the selected section patch");
        requireValue(material->densityKilogramsPerCubicMeter, positive ? 5 : 1.75, "section trace [kg/m³]");
        require(world::readSectionTrace(*section, 0, {0.625, 0.125}).has_value() != positive,
                "section trace admitted a coordinate outside the selected triangular support");
    }

    const world::Vector3Double direction{0, 0, 1};
    const auto rayOrigin = addVectors(origin, {0.25, 0.25, -3});
    const auto throughContact = world::readSurfaceTraceRay(view, rayOrigin, direction);
    const auto legacy = world::readSurfaceRay(view, rayOrigin, direction);
    require(throughContact && legacy && throughContact->fields == view->fields &&
                throughContact->crossings.size() == 2 && legacy->crossings.size() == 2,
            "a joined contact must not add an exterior ray crossing");
    for (std::size_t crossing = 0; crossing < legacy->crossings.size(); ++crossing) {
        require(legacy->crossings[crossing] == throughContact->crossings[crossing].crossing,
                "detailed ray geometry differs from the S01 result");
    }
    const auto throughVacuum = world::readSurfaceTraceRay(view, addVectors(origin, {1.25, 0.25, -3}), direction);
    require(throughVacuum && throughVacuum->crossings.size() == 2, "uncovered wall must give an exterior exit");
    const auto& exit = throughVacuum->crossings.back();
    require(exit.crossing.positionMeters == addVectors(origin, {1.25, 0.25, 0}) &&
                exit.outwardUnitNormal == world::Vector3Double{0, 0, 1},
            "wrong exact crossing or normal at exposed lower wall");
    requireValue(exit.occupiedSide.densityKilogramsPerCubicMeter, 2.75, "exterior ray trace [kg/m³]");
}

void checkGap(world::Vector3Double origin, double upperHeightMeters) {
    const auto view = assembleContact(origin, upperHeightMeters);
    const auto lower = world::readMatterContacts(view, 0, wallCrop(origin));
    require(lower && lower->patches.size() == 1 && !lower->patches.front().oppositePoint,
            "a real gap was reported as shared contact");
    requireValue(exposedArea(*lower), 2, "complete lower wall beside a gap [m²]");
    const auto ray = world::readSurfaceTraceRay(view, addVectors(origin, {0.25, 0.25, -3}), {0, 0, 1});
    require(ray && ray->crossings.size() == 4 && !ray->crossings[1].crossing.entering &&
                ray->crossings[2].crossing.entering,
            "the ray merged a positive vacuum gap");
    requireValue(ray->crossings[1].crossing.positionMeters.coordinateZ, origin.coordinateZ, "lower gap wall [m]");
    requireValue(ray->crossings[2].crossing.positionMeters.coordinateZ, upperHeightMeters, "upper gap wall [m]");
}

void checkContinuousSubdivision(world::Vector3Double origin) {
    const auto view = assembleContact(origin, origin.coordinateZ, true);
    const auto contact = world::readMatterContacts(view, 0, wallCrop(origin));
    require(contact.has_value(), "unable to read continuous subdivision");
    const auto& patch = sharedPatch(*contact, 1);
    require(patch.oppositeState.has_value(), "continuous subdivision appeared as vacuum");
    requireValue(patch.ownerState.densityKilogramsPerCubicMeter, 7.0 / 3, "continuous lower trace [kg/m³]");
    requireValue(patch.oppositeState->densityKilogramsPerCubicMeter, 7.0 / 3, "continuous upper trace [kg/m³]");
}

void checkInclinedContact() {
    std::array volumes{makeBody({}, 2, -1.5, {1, 0, 0}, 2), makeBody({}, 1, 1.5, {0, -2, 0}, 1.25)};
    for (auto& volume : volumes) {
        for (auto& corner : volume.extent.cornersMeters) {
            corner.coordinateZ += corner.coordinateX;
        }
    }
    const auto view = world::makeMatterView(volumes, 41, {{{-4, -4, -4}, {4, 4, 4}}, 0.5, 6000}).value();
    const auto lower = world::readMatterContacts(view, 0, {{0, 0, 0}, {2, 2, 2}});
    const auto upper = world::readMatterContacts(view, 1, {{0, 0, 0}, {2, 2, 2}});
    require(lower && upper, "inclined contact query failed");
    const auto& first = sharedPatch(*lower, 1);
    const auto& second = sharedPatch(*upper, 0);
    const double diagonal = std::sqrt(0.5);
    requireValue(first.areaSquareMeters, diagonal, "inclined contact area [m²]");
    requireValue(second.areaSquareMeters, diagonal, "reverse inclined contact area [m²]");
    require(first.outwardUnitNormal == world::Vector3Double{-diagonal, 0, diagonal} &&
                second.outwardUnitNormal == world::Vector3Double{diagonal, 0, -diagonal},
            "inclined contact normals must be exact opposites");
    const auto section = world::readExactSection(view, {{0, 0, 0}, {2, 0, 2}, {0, 2, 0}, true});
    require(section && section->patches.size() == 1 && section->patches[0].point == 1,
            "inclined section did not choose the plus side");
    requireValue(section->patches[0].areaSquareMeters, diagonal, "inclined section area [m²]");
}
} // namespace

bool checkSpatialContacts() try {
    checkInclinedContact();
    checkContactSectionPrecision();
    checkThinContactStability();
    for (const auto origin : {world::Vector3Double{}, world::Vector3Double{6'371'000.5, 128, 6'371'000.5}}) {
        const auto view = assembleContact(origin, origin.coordinateZ);
        checkPartialContact(view, origin);
        checkSectionAndRay(view, origin);
        auto alternateLayout = view->layout;
        alternateLayout.cellWidthMeters = 0.27;
        const auto rebuilt = world::rebuildIndex(view, alternateLayout);
        require(rebuilt && (*rebuilt)->fields == view->fields, "index rebuild replaced committed contact fields");
        checkPartialContact(*rebuilt, origin);
        checkSectionAndRay(*rebuilt, origin);
        checkGap(origin, origin.coordinateZ + 0.05);
        checkContinuousSubdivision(origin);
    }
    const world::Vector3Double translated{0, 0, 6'371'000.5};
    checkGap(translated, std::nextafter(translated.coordinateZ, std::numeric_limits<double>::infinity()));
    std::puts("contact controls | 0.5 m² shared, 1.5 m² exposed, opposite normals, both affine traces, "
              "oriented sections, 5 cm and adjacent-binary64 gaps, stable after reindexing");
    return true;
} catch (const std::exception& error) {
    std::fprintf(stderr, "contact controls | %s\n", error.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
