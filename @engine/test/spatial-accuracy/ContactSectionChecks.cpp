#include "ContactSectionChecks.hpp"

#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "matter-section/fn/ReadSectionTrace.hpp"
#include "matter-section/schema/SectionPrecision.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <cmath>
#include <stdexcept>

namespace derivean::engine::test::spatialAccuracy {
namespace {
constexpr double lowerHeightMeters = 0.25;
constexpr world::SpatialLayout layout{{{-4, -4, -4}, {8, 4, 4}}, 0.5, 6000};

world::MaterialPointInput body(world::Vector3Double corner, double sideMeters, double heightMeters, double slope = 0) {
    return {
        {{corner, addVectors(corner, {sideMeters, 0, slope * sideMeters}), addVectors(corner, {0, sideMeters, 0}),
          addVectors(corner, {0, 0, heightMeters})}},
        {{1, 1}},
        0,
        {},
    };
}

world::MaterialPointInput distantBody(bool gradient) {
    auto volume = body({4, 0, 0}, 1, 1.5);
    if (gradient) {
        volume.fieldGradients.push_back({world::MaterialFieldQuantity::componentMass, 1, {1, 0, 0}});
    }
    return volume;
}

void checkGapAndTrace(const world::MaterialPointInput& distant) {
    const double upperHeightMeters = std::nextafter(lowerHeightMeters, 1.0);
    const double gapMeters = upperHeightMeters - lowerHeightMeters;
    const std::array volumes{body({0, 0, lowerHeightMeters}, 2, -1.5), body({0, 0, upperHeightMeters}, 1, 1.5),
                             distant};
    const auto view = world::makeMatterView(volumes, 41, layout).value();

    // The entire cut between the two adjacent binary64 heights is vacuum except possible line contact at its ends.
    const auto gap = world::readExactSection(view, {{0, 0, lowerHeightMeters}, {3, 0, gapMeters}, {0, 3, 0}, true});
    if (!gap || !gap->patches.empty() || gap->precision != world::SectionPrecision::exactGeometry) {
        throw std::runtime_error("the exact section through a single-spacing gap must be empty");
    }
    const world::SectionPlane wall{{0, 0, upperHeightMeters}, {3, 0, 0}, {0, 3, 0}, true};
    const auto upper = world::readExactSection(view, wall);
    if (!upper || upper->patches.size() != 1 || upper->patches.front().point != 1 ||
        upper->patches.front().areaSquareMeters != 0.5) {
        throw std::runtime_error("the inward exact section of the upper gap boundary must cover its 0.5 m² face");
    }

    // The exact patch satisfies horizontal + vertical <= 1/3. Rounding its vertices reduces that to
    // horizontal + vertical <= binary64(1/3), and would reject the first of these two trace coordinates.
    const double insideVertical = 1.0 / 12;
    const auto inside = world::readSectionTrace(*upper, 0, {0.25, insideVertical});
    const auto outside = world::readSectionTrace(*upper, 0, {0.25, std::nextafter(insideVertical, 1.0)});
    if (!inside || inside->densityKilogramsPerCubicMeter != 4 || outside) {
        throw std::runtime_error("the exact upper boundary trace must accept just the point within the triangle");
    }
}

void checkExplicitPaths(const world::MaterialPointInput& distant) {
    constexpr double slope = 0.125;
    std::array volumes{body({0, 0, lowerHeightMeters}, 2, -1.5, slope), body({0, 0, lowerHeightMeters}, 2, 1.5, slope),
                       distant};
    const auto view = world::makeMatterView(volumes, 42, layout).value();

    // A plane just above the shared inclined face lies inside upper matter. The S01 projection
    // places it at the shared boundary and selects the requested lower side.
    constexpr world::SectionPlane plane{{0, 0, lowerHeightMeters + 0x1p-53}, {2, 0, 0.25}, {0, 2, 0}, false};
    const auto projection = world::readSection(view, plane);
    const auto exact = world::readExactSection(view, plane);
    if (!projection || projection->precision != world::SectionPrecision::roundedProjection ||
        projection->patches.size() != 1 || projection->patches.front().point != 0 || !exact ||
        exact->precision != world::SectionPrecision::exactGeometry || exact->patches.size() != 1 ||
        exact->patches.front().point != 1) {
        throw std::runtime_error("the rounded projection and exact cut must each retain their selected support");
    }
    constexpr world::SectionCoordinate interior{0.25, 0.25};
    const auto projectionTrace = world::readSectionTrace(*projection, 0, interior);
    const auto exactTrace = world::readSectionTrace(*exact, 0, interior);
    if (!projectionTrace || !exactTrace || projectionTrace->densityKilogramsPerCubicMeter != 1 ||
        exactTrace->densityKilogramsPerCubicMeter != 1) {
        throw std::runtime_error("the two section traces must each use the reading's own geometry and local owner");
    }

    volumes[0].fieldGradients.push_back({world::MaterialFieldQuantity::componentMass, 1, {1, 0, 0}});
    const auto locallyAffine = world::makeMatterView(volumes, 43, layout).value();
    const auto roundedAffine = world::readSection(locallyAffine, plane);
    if (!roundedAffine || world::readSectionTrace(*roundedAffine, 0, interior)) {
        throw std::runtime_error("the rounded projection must require exact geometry for its affine owner");
    }
}
} // namespace

void checkContactSectionPrecision() {
    for (const bool gradient : {false, true}) {
        const auto distant = distantBody(gradient);
        checkGapAndTrace(distant);
        checkExplicitPaths(distant);
    }
}
} // namespace derivean::engine::test::spatialAccuracy
