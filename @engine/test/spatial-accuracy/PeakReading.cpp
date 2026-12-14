#include "PeakReading.hpp"

#include "PeakReadingCase.hpp"
#include "SpatialReadingFixtures.hpp"
#include "matter-field/schema/ComponentDensity.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-query/schema/QueryNumericalQuality.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-range/schema/RangeEndpoint.hpp"
#include "matter-range/schema/RangeQuantity.hpp"
#include "matter-range/schema/RangeRequest.hpp"
#include "matter-range/schema/StrictExceedance.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <format>
#include <limits>
#include <span>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using namespace fixtures;

double componentDensity(const world::MaterialFieldSample& sample, std::uint32_t component) {
    const auto found = std::ranges::find(sample.components, component, &world::ComponentDensity::component);
    return found == sample.components.end() ? 0 : found->kilogramsPerCubicMeter;
}

double componentMass(std::span<const world::ComponentMass> components, std::uint32_t component) {
    const auto found = std::ranges::find(components, component, &world::ComponentMass::component);
    return found == components.end() ? 0 : found->kilograms;
}

void checkEndpoint(const world::RangeEndpoint& endpoint, double expected, double tolerance, std::string_view name) {
    require(endpoint.lower <= endpoint.upper, "inverted range endpoint enclosure");
    compare(endpoint.lower, expected, tolerance, std::format("{} lower enclosure (kg/m^3)", name));
    compare(endpoint.upper, expected, tolerance, std::format("{} upper enclosure (kg/m^3)", name));
}

void checkPeakRange(const world::MatterView& view, double peakMeters, world::Vector3Double translation,
                    double positionToleranceMeters, double densityTolerance) {
    const world::RangeRequest request{world::RangeQuantity::componentDensity, peakComponent, densityTolerance, 1.0};
    const auto range = checked(world::readRange(view, peakBox(0, 1, translation), request), "full peak range");
    require(range.fields == view->fields && range.quality == world::QueryNumericalQuality::certifiedEnclosure &&
                range.touchesMatter && range.hasPositiveVolume && range.minimum && range.maximum &&
                range.strictExceedance == world::StrictExceedance::yes,
            "full peak range must certify its support, endpoints and the >1 kg/m^3 witness");
    checkEndpoint(*range.minimum, 0, densityTolerance, "minimum");
    checkEndpoint(*range.maximum, 2, densityTolerance, "maximum");
    compare(range.maximum->positionMeters.coordinateX - translation.coordinateX, peakMeters, positionToleranceMeters,
            "represented peak position (m)");
    const auto point =
        checked(world::readPosition(view, world::addVectors(translation, {peakMeters, 0.37, 0.63})), "peak point");
    require(point.fields == view->fields && point.sample.has_value(), "peak point lost its source or material sample");
    compare(componentDensity(*point.sample, peakComponent), 2, densityTolerance, "apex density (kg/m^3)");
    std::printf("peak range | local apex %.12f m, maximum [%.12f, %.12f] kg/m^3\n",
                range.maximum->positionMeters.coordinateX - translation.coordinateX, range.maximum->lower,
                range.maximum->upper);
}

void checkPartition(const world::MatterView& view, std::span<const double> cuts, double peakMeters,
                    world::Vector3Double translation, double toleranceKilograms, std::string_view name) {
    double sum = 0;
    for (std::size_t index = 1; index < cuts.size(); ++index) {
        const auto crop = checked(world::readVolume(view, peakBox(cuts[index - 1], cuts[index], translation)), name);
        require(crop.fields == view->fields, "peak crop did not retain the same inventory");
        const double mass = componentMass(crop.components, peakComponent);
        compare(mass, expectedPeakMassKilograms(cuts[index - 1], cuts[index], peakMeters), toleranceKilograms,
                std::format("{} x=[{}, {}] m component mass (kg)", name, cuts[index - 1], cuts[index]));
        sum += mass;
    }
    compare(sum, 0.10, toleranceKilograms, std::format("{} summed mass (kg)", name));
    std::printf("peak %.*s | %zu boxes, %.15g kg, error %+.3g kg\n", static_cast<int>(name.size()), name.data(),
                cuts.size() - 1, sum, sum - 0.10);
}

void checkTangencies(const world::MatterView& view) {
    constexpr double tolerance = peakDensityToleranceKilogramsPerCubicMeter;
    const auto apex = world::Vector3Double{peakCoordinateMeters, 0.25, 0.5};
    const world::RangeRequest request{world::RangeQuantity::componentDensity, backgroundComponent, tolerance, 1.0};
    const auto touch = checked(world::readRange(view, peakBox(peakCoordinateMeters, peakCoordinateMeters), request),
                               "tangent apex plane");
    require(touch.touchesMatter && !touch.hasPositiveVolume && touch.minimum && touch.maximum &&
                touch.strictExceedance == world::StrictExceedance::yes,
            "apex tangency must have zero measure and both traces");
    checkEndpoint(*touch.minimum, 1, tolerance, "left tangent trace");
    checkEndpoint(*touch.maximum, 3, tolerance, "right tangent trace");
    const auto atBox = [&](world::Vector3Double toward) {
        const auto trace = checked(world::readPosition(view, apex, toward), "oriented point at apex");
        require(trace.sample && trace.fields == view->fields && trace.towardDirection,
                "an oriented apex trace must identify its side and the committed inventory");
        return componentDensity(*trace.sample, backgroundComponent);
    };
    compare(atBox({-1, 0, 0}), 1, tolerance, "oriented left trace (kg/m^3)");
    compare(atBox({1, 0, 0}), 3, tolerance, "oriented right trace (kg/m^3)");
    const auto defaultTrace = checked(world::readPosition(view, apex), "default apex trace");
    require(defaultTrace.sample.has_value(), "default point did not select the positive X trace");
    compare(componentDensity(*defaultTrace.sample, backgroundComponent), 3, tolerance, "default trace (kg/m^3)");

    const auto approach = checked(world::readRange(view, peakBox(0.25, peakCoordinateMeters), request),
                                  "left box that just touches the right material");
    require(approach.hasPositiveVolume && approach.maximum, "left crop lost the incident right trace");
    checkEndpoint(*approach.maximum, 3, tolerance, "right trace at the crop boundary");
    const auto volume = checked(world::readVolume(view, peakBox(0.25, peakCoordinateMeters)), "left approach volume");
    compare(componentMass(volume.components, backgroundComponent), peakCoordinateMeters - 0.25,
            peakMassToleranceKilograms, "left crop must give no mass to right trace (kg)");
    const world::RangeRequest exceedsThree{world::RangeQuantity::componentDensity, backgroundComponent, tolerance, 3.0};
    const auto equal = checked(world::readRange(view, peakBox(0.25, peakCoordinateMeters), exceedsThree),
                               "threshold equal to maximum");
    require(equal.strictExceedance == world::StrictExceedance::no, "strict >3 must exclude an exactly 3 kg/m^3 trace");
}

void checkUnknownAndInvalid(const world::MatterView& view) {
    const auto vacuum = checked(world::readPosition(view, {0.5, 1.5, 0.5}), "known vacuum");
    require(vacuum.fields == view->fields && !vacuum.sample && !vacuum.material,
            "known vacuum must retain the snapshot and have no matter state");
    const world::RangeRequest pressure{world::RangeQuantity::pressure, 0, 1, 100000};
    const auto unavailable = checked(world::readRange(view, peakBox(0, 1), pressure), "unsupported pressure");
    require(unavailable.touchesMatter && unavailable.quality == world::QueryNumericalQuality::unresolved &&
                !unavailable.minimum && !unavailable.maximum && !unavailable.reason.empty() &&
                unavailable.strictExceedance == world::StrictExceedance::undecided,
            "absent pressure law must leave the range undecided without numeric bounds");
    const auto missing = world::readPosition({}, {0.5, 1.5, 0.5});
    require(!missing && !missing.error().empty(), "missing snapshot must not read as known vacuum");
    require(!world::readPosition(view, {std::numeric_limits<double>::quiet_NaN(), 0, 0}),
            "non-finite point was accepted");
    require(!world::readPosition(view, {peakCoordinateMeters, 0.25, 0.5}, {}), "zero side direction was accepted");
    require(!world::readVolume(view, peakBox(0.5, 0.5)), "zero-volume box was accepted as an integral");
    require(!world::readRange(view, peakBox(0.75, 0.25)), "inverted range box was accepted");
}

void checkPeakPartitions(const world::MatterView& view, double peakMeters, world::Vector3Double translation,
                         double toleranceKilograms) {
    constexpr std::array whole{0.0, 1.0};
    constexpr std::array four{0.0, 0.25, 0.5, 0.75, 1.0};
    const std::array uneven{
        0.0, 0.07, peakMeters - 0.043, peakMeters - 0.021, peakMeters, peakMeters + 0.024, peakMeters + 0.049, 1.0};
    std::array<double, 101> dense{};
    for (std::size_t mark = 0; mark < dense.size(); ++mark) {
        dense[mark] = static_cast<double>(mark) / (dense.size() - 1);
    }
    checkPartition(view, whole, peakMeters, translation, toleranceKilograms, "whole");
    checkPartition(view, four, peakMeters, translation, toleranceKilograms, "four even");
    checkPartition(view, dense, peakMeters, translation, toleranceKilograms, "100 even");
    checkPartition(view, uneven, peakMeters, translation, toleranceKilograms, "seven uneven");
}
} // namespace

bool checkSpatialPeakReading() try {
    const auto inputs = peakInputs(peakCoordinateMeters, {});
    const auto original = checked(world::makeMatterView(inputs, peakRevision, peakLayout(0.25)), "commit peak");
    checkPeakRange(original, peakCoordinateMeters, {}, 1e-10, peakDensityToleranceKilogramsPerCubicMeter);
    checkPeakPartitions(original, peakCoordinateMeters, {}, peakMassToleranceKilograms);
    checkTangencies(original);
    checkPeakIndexBoundary();
    checkUnknownAndInvalid(original);
    checkPeakReadStability(original);

    constexpr world::Vector3Double translation{6371000, -2352000, 1590000};
    constexpr double movedPeakMeters = 0.62;
    const auto moved = checked(
        world::makeMatterView(peakInputs(movedPeakMeters, translation), peakRevision, peakLayout(0.25, translation)),
        "commit shifted peak in planet coordinates");
    const double coordinateSpacing =
        std::nextafter(translation.coordinateX, std::numeric_limits<double>::infinity()) - translation.coordinateX;
    const double densityAllowance = 2 * coordinateSpacing * peakSlopeKilogramsPerFourthPowerMeter;
    checkPeakRange(moved, movedPeakMeters, translation, 1e-10 + coordinateSpacing,
                   peakDensityToleranceKilogramsPerCubicMeter + densityAllowance);
    checkPeakPartitions(moved, movedPeakMeters, translation,
                        peakMassToleranceKilograms + 0.10 * densityAllowance + 4 * coordinateSpacing);
    checkSpatialReadingNumerics();
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09d peak production reads failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
