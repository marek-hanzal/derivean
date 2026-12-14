// The 347-line neighborhood suite keeps its fixtures and common exact-contact checks together.

#include "NeighborhoodChecks.hpp"
#include "../spatial-accuracy/SpatialReadingFixtures.hpp"
#include "interaction-neighborhood/fn/ReadInteractionNeighborhood.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-sphere/fn/ReadMatterSphere.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <format>
#include <limits>
#include <string_view>
#include <vector>

namespace derivean::engine::test::interaction {
namespace {
using namespace spatialAccuracy::fixtures;
using simulation::InteractionCandidateUse;
using simulation::InteractionNeighborhood;
using simulation::InteractionNeighborhoodQuery;
using world::MaterialFieldQuantity;
using world::Vector3Double;

constexpr world::SpaceBox faceSupport{{}, {1, 1, 0}};
constexpr double faceAreaSquareMeters = 0.5;
constexpr double densityKilogramsPerCubicMeter = 64;
constexpr double baseEnergyJoulesPerCubicMeter = 1024;
constexpr double amplitude = 8;
// With at most four patches, these budgets cover the rounding of extensive fixture
// values, the exact reader's final rounding and the test's area-weighted reduction.
constexpr double energyToleranceJoulesPerCubicMeter = 2e-12;
constexpr double velocityToleranceMetersPerSecond = 2e-15;

world::MaterialPointInput affineInput(world::MaterialVolume extent, bool quadratic) {
    Vector3Double center{};
    const auto extentX = std::ranges::minmax(extent.cornersMeters, {}, &Vector3Double::coordinateX);
    for (const auto corner : extent.cornersMeters) {
        center = world::addVectors(center, world::scaleVector(corner, 0.25));
    }
    const double lower = extentX.min.coordinateX;
    const double upper = extentX.max.coordinateX;
    // The finer control supplies independent values of the quadratic at its new coordinates.
    const double slope = quadratic ? amplitude * (lower + upper) : amplitude;
    const double intercept =
        quadratic ? baseEnergyJoulesPerCubicMeter - amplitude * lower * upper : baseEnergyJoulesPerCubicMeter;
    const double volume = world::materialVolumeCubicMeters(extent);
    const double mass = densityKilogramsPerCubicMeter * volume;
    return {extent,
            {{1, mass}},
            (intercept + slope * center.coordinateX) * volume,
            world::scaleVector({-center.coordinateY, center.coordinateX, 0}, mass),
            {{MaterialFieldQuantity::internalEnergy, 0, {slope, 0, 0}},
             {MaterialFieldQuantity::momentumX, 0, {0, -densityKilogramsPerCubicMeter, 0}},
             {MaterialFieldQuantity::momentumY, 0, {densityKilogramsPerCubicMeter, 0, 0}}}};
}

world::MatterView affineBody(bool fine, bool quadratic) {
    constexpr Vector3Double origin{};
    constexpr Vector3Double first{1, 0, 0};
    constexpr Vector3Double second{0, 1, 0};
    constexpr Vector3Double peak{0.5, 0.25, 1};
    constexpr Vector3Double firstMidpoint{0.5, 0, 0};
    constexpr Vector3Double secondMidpoint{0, 0.5, 0};
    constexpr Vector3Double diagonalMidpoint{0.5, 0.5, 0};
    std::vector inputs{affineInput({{origin, first, second, {0, 0, -1}}}, quadratic)};
    if (fine) {
        for (const auto& extent :
             std::array<world::MaterialVolume, 4>{{{{origin, firstMidpoint, secondMidpoint, peak}},
                                                   {{first, diagonalMidpoint, firstMidpoint, peak}},
                                                   {{second, secondMidpoint, diagonalMidpoint, peak}},
                                                   {{firstMidpoint, diagonalMidpoint, secondMidpoint, peak}}}}) {
            inputs.push_back(affineInput(extent, quadratic));
        }
    } else {
        inputs.push_back(affineInput({{origin, first, second, peak}}, quadratic));
    }
    // The extra owners give an exact tangency and a box candidate outside the short sphere.
    inputs.push_back(affineInput({{{{1.25, 0.5, 0}, {1.375, 0.5, 0}, {1.25, 0.625, 0}, {1.25, 0.5, 0.125}}}}, false));
    inputs.push_back(
        affineInput({{{{1.125, 1.125, 0}, {1.25, 1.125, 0}, {1.125, 1.25, 0}, {1.125, 1.125, 0.125}}}}, false));
    return checked(world::makeMatterView(inputs, 41, {{{-2, -2, -2}, {2, 2, 2}}, 0.25, 8192}), "commit affine body");
}

InteractionCandidateUse candidateUse(const InteractionNeighborhood& reading, std::uint32_t point) {
    const auto candidate = std::ranges::find(reading.candidates, point, &simulation::InteractionCandidate::point);
    require(candidate != reading.candidates.end(), std::format("point {} missing from the sphere candidates", point));
    return candidate->use;
}

bool sameTrace(const world::MaterialFieldSample& sample, const world::MaterialFieldSample& expected) {
    return sample.densityKilogramsPerCubicMeter == expected.densityKilogramsPerCubicMeter &&
           sample.internalEnergyJoulesPerCubicMeter == expected.internalEnergyJoulesPerCubicMeter &&
           sample.momentumKilogramMetersPerSecondPerCubicMeter ==
               expected.momentumKilogramMetersPerSecondPerCubicMeter &&
           sample.velocityMetersPerSecond == expected.velocityMetersPerSecond &&
           std::ranges::equal(sample.components, expected.components, [](const auto& first, const auto& second) {
               return first.component == second.component &&
                      first.kilogramsPerCubicMeter == second.kilogramsPerCubicMeter;
           });
}

void compareContacts(const world::MatterContactReading& actual, const world::MatterContactReading& reference) {
    require(actual.fields == reference.fields && actual.point == reference.point &&
                actual.exactCentroidsMeters == reference.exactCentroidsMeters &&
                actual.exactPolygonsMeters == reference.exactPolygonsMeters &&
                actual.patches.size() == reference.patches.size(),
            "search envelope changed exact patch geometry");
    for (std::size_t patchIndex = 0; patchIndex < actual.patches.size(); ++patchIndex) {
        const auto& patch = actual.patches[patchIndex];
        const auto& expected = reference.patches[patchIndex];
        require(patch.oppositePoint == expected.oppositePoint && patch.polygonMeters == expected.polygonMeters &&
                    patch.outwardUnitNormal == expected.outwardUnitNormal &&
                    patch.areaSquareMeters == expected.areaSquareMeters &&
                    sameTrace(patch.ownerState, expected.ownerState) &&
                    patch.oppositeState.has_value() == expected.oppositeState.has_value() &&
                    (!patch.oppositeState || sameTrace(*patch.oppositeState, *expected.oppositeState)),
                "search envelope changed patch support");
    }
}

void checkNeighborhoodLimits() {
    const auto matter = affineBody(false, false);
    constexpr double radiusMeters = 1.25; // The far corner (0.75, 1, 0) completes a 3-4-5 triangle.
    InteractionNeighborhoodQuery query{0, {}, radiusMeters, {{}, {0.75, 1, 0}}};
    for (const int expectedTwiceAreaSixteenths : {15, -15}) {
        const auto reading = checked(simulation::readInteractionNeighborhood(matter, query), "read at the exact reach");
        require(reading.contacts.exactPolygonsMeters.size() == 1, "expected one exact polygon at the reach limit");
        const auto& polygon = reading.contacts.exactPolygonsMeters.front();
        // Shoelace area in XY must be positive for the lower owner and negative for the upper owner.
        world::ExactPosition::value_type twiceArea{};
        for (std::size_t corner = 0; corner < polygon.size(); ++corner) {
            const auto& first = polygon[corner];
            const auto& second = polygon[(corner + 1) % polygon.size()];
            twiceArea += first[0] * second[1] - first[1] * second[0];
        }
        require(twiceArea * 16 == expectedTwiceAreaSixteenths,
                std::format("wrong exact outward polygon winding for owner {}", query.owner));
        ++query.owner;
    }
    const auto reject = [&](InteractionNeighborhoodQuery invalid, std::string_view description) {
        require(!simulation::readInteractionNeighborhood(matter, invalid), description);
    };
    query.owner = static_cast<std::uint32_t>(matter->fields->extents.size());
    reject(query, "accepted an owner index past the snapshot");
    query.owner = 0;
    query.searchRadiusMeters = std::nextafter(radiusMeters, 0);
    reject(query, "accepted a radius one binary64 value below the far corner");
    query.searchRadiusMeters = radiusMeters;
    query.supportMeters.lowerMeters.coordinateX = 1;
    reject(query, "accepted unordered contact support");
    query.supportMeters.lowerMeters.coordinateX = 0;
    query.supportMeters.upperMeters.coordinateZ = std::numeric_limits<double>::infinity();
    reject(query, "accepted infinite contact support");
    query.supportMeters.upperMeters.coordinateZ = std::numeric_limits<double>::quiet_NaN();
    reject(query, "accepted NaN contact support");

    constexpr double maximum = std::numeric_limits<double>::max();
    query = {0, {}, maximum, faceSupport};
    const auto maximumReading =
        checked(simulation::readInteractionNeighborhood(matter, query), "read at maximum finite radius");
    require(maximumReading.candidates.size() == matter->fields->extents.size(),
            "maximum radius lost occupied candidates");
    for (const auto& candidate : maximumReading.candidates) {
        require(candidate.use != InteractionCandidateUse::outsideSphere &&
                    candidate.use != InteractionCandidateUse::sphereTangency,
                "maximum radius lost positive-volume support");
    }
    query.centerMeters.coordinateX = 1;
    const auto overflow = simulation::readInteractionNeighborhood(matter, query);
    const auto sphere = world::readMatterSphere(matter, query.centerMeters, query.searchRadiusMeters);
    require(!overflow && !sphere && overflow.error() == sphere.error(),
            "contact selection lost the sphere bounds error");
}

template <typename Read> double medianMicroseconds(Read read) {
    read();
    std::array<double, 5> samples{};
    for (auto& sample : samples) {
        const auto start = std::chrono::steady_clock::now();
        for (int repeat = 0; repeat < 8; ++repeat) {
            read();
        }
        sample = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - start).count() / 8;
    }
    std::ranges::sort(samples);
    return samples[samples.size() / 2];
}

double checkAffineBody(bool fine, bool quadratic) {
    const auto matter = affineBody(fine, quadratic);
    InteractionNeighborhoodQuery query{0, {0.5, 0.5, 0}, 0.75, faceSupport};
    const auto shortReading =
        checked(simulation::readInteractionNeighborhood(matter, query), "read short neighborhood");
    const auto direct = checked(world::readMatterContactsWithExactCentroids(matter, query.owner, query.supportMeters),
                                "read direct affine contact");
    const std::uint32_t tangent = fine ? 5 : 2;
    require(shortReading.matter == matter && shortReading.query.searchRadiusMeters == query.searchRadiusMeters &&
                candidateUse(shortReading, 0) == InteractionCandidateUse::owner &&
                candidateUse(shortReading, tangent) == InteractionCandidateUse::sphereTangency &&
                candidateUse(shortReading, tangent + 1) == InteractionCandidateUse::outsideSphere,
            "short sphere did not identify its source, tangency and excluded box candidate");

    query.searchRadiusMeters = 1.25;
    const auto wide = checked(simulation::readInteractionNeighborhood(matter, query), "read wide neighborhood");
    compareContacts(shortReading.contacts, direct);
    compareContacts(wide.contacts, direct);
    require(candidateUse(wide, tangent) == InteractionCandidateUse::noContactInSupport &&
                candidateUse(wide, tangent + 1) == InteractionCandidateUse::noContactInSupport,
            "enlarging the sphere gave a detached piece contact influence");

    auto croppedQuery = query;
    croppedQuery.supportMeters.upperMeters.coordinateX = 0.5;
    const auto cropped = checked(simulation::readInteractionNeighborhood(matter, croppedQuery), "read smaller support");
    double croppedArea = 0;
    for (const auto& patch : cropped.contacts.patches) {
        croppedArea += patch.oppositePoint ? patch.areaSquareMeters : 0;
    }
    compare(croppedArea, 0.375, 0, "deliberately cropped contact (m²)");
    query.searchRadiusMeters = 0.5;
    require(!simulation::readInteractionNeighborhood(matter, query), "incomplete search envelope accepted");
    require(!simulation::readInteractionNeighborhood(matter, {0, {}, 0, {{}, {}}}),
            "zero search radius accepted for point support");
    query.searchRadiusMeters = 0.75;

    double area = 0;
    double integratedEnergyJoulesPerMeter = 0;
    std::size_t patchCount = 0;
    for (const auto& patch : wide.contacts.patches) {
        require(patch.oppositePoint && patch.oppositeState && patch.oppositeState->velocityMetersPerSecond &&
                    candidateUse(wide, *patch.oppositePoint) == InteractionCandidateUse::contactInSupport,
                "affine contact is missing its occupied peer or one-sided trace");
        const auto& velocity = *patch.oppositeState->velocityMetersPerSecond;
        compare(velocity.coordinateX, -patch.positionMeters.coordinateY, velocityToleranceMetersPerSecond,
                "rigid rotation X trace (m/s)");
        compare(velocity.coordinateY, patch.positionMeters.coordinateX, velocityToleranceMetersPerSecond,
                "rigid rotation Y trace (m/s)");
        compare(velocity.coordinateZ, 0, 0, "rigid rotation Z trace (m/s)");
        area += patch.areaSquareMeters;
        integratedEnergyJoulesPerMeter +=
            patch.areaSquareMeters * patch.oppositeState->internalEnergyJoulesPerCubicMeter;
        ++patchCount;
    }
    compare(area, faceAreaSquareMeters, 0, "affine face area (m²)");
    require(patchCount == (fine ? 4 : 1), "expected one coarse or four refined patches");
    if (!quadratic) {
        const auto directTime = medianMicroseconds([&] {
            checked(world::readMatterContactsWithExactCentroids(matter, query.owner, query.supportMeters),
                    "time direct");
        });
        const auto sphereTime = medianMicroseconds([&] {
            checked(world::readMatterSphere(matter, query.centerMeters, query.searchRadiusMeters), "time sphere");
        });
        const auto combinedTime = medianMicroseconds([&] {
            checked(simulation::readInteractionNeighborhood(matter, query), "time diagnostic neighborhood");
        });
        std::printf("neighborhood affine | candidates %zu, patches %zu, median direct %.2f µs, sphere %.2f µs, "
                    "combined %.2f µs\n",
                    shortReading.candidates.size(), patchCount, directTime, sphereTime, combinedTime);
    }
    return integratedEnergyJoulesPerMeter / area;
}

void checkThinLayer(double gapMeters) {
    constexpr Vector3Double origin{-2'496'000, 1'872'000, 2'340'000};
    constexpr double lowerHeight = 0.046875;
    constexpr double thinThickness = 0.05;
    const auto position = [&](Vector3Double local) {
        return world::addVectors(origin, local);
    };
    const world::SpaceBox lower{origin, position({0.125, 0.125, lowerHeight})};
    const double upperStart = lowerHeight + gapMeters;
    const world::SpaceBox upper{position({0, 0, upperStart}), position({0.125, 0.125, upperStart + thinThickness})};
    std::vector<world::MaterialPointInput> inputs;
    const auto material = [](std::uint32_t component, double density) {
        return [=](const world::MaterialVolume& extent) {
            const auto volume = world::materialVolumeCubicMeters(extent);
            return world::MaterialPointInput{extent, {{component, density * volume}}, 1024 * volume, {}};
        };
    };
    appendBox(inputs, lower, material(1, 2048));
    appendBox(inputs, upper, material(2, 4096));
    const auto matter =
        checked(world::makeMatterView(
                    inputs, 41, {{position({-0.125, -0.125, -0.125}), position({0.25, 0.25, 0.25})}, 0.0625, 8192}),
                "commit 5 cm layer and lower bank");
    const auto center = position({0.0625, 0.0625, lowerHeight + gapMeters / 2});
    const auto crop = world::SpaceBox{position({0, 0, lowerHeight}), lower.upperMeters};
    const auto reading = checked(simulation::readInteractionNeighborhood(matter, {4, center, 0.125, crop}),
                                 "read contact near the 5 cm layer");
    const auto direct =
        checked(world::readMatterContactsWithExactCentroids(matter, 4, crop), "read thin contact directly");
    compareContacts(reading.contacts, direct);
    require(reading.contacts.patches.size() == 1, "thin-layer control expected one planar patch");
    require(candidateUse(reading, 6) ==
                (gapMeters ? InteractionCandidateUse::noContactInSupport : InteractionCandidateUse::contactInSupport),
            "upper bank's contact classification disagrees with gap geometry");
    const auto& patch = reading.contacts.patches.front();
    compare(patch.areaSquareMeters, 0.0078125, 0, "bank triangle area (m²)");
    compare(patch.ownerState.densityKilogramsPerCubicMeter, 2048, 1e-10, "lower one-sided density (kg/m³)");
    require(patch.oppositePoint.has_value() == (gapMeters == 0) && patch.oppositeState.has_value() == (gapMeters == 0),
            "contact path connects through vacuum or loses the upper trace of the jump");
    if (patch.oppositeState) {
        compare(patch.oppositeState->densityKilogramsPerCubicMeter, 4096, 1e-10, "upper one-sided density (kg/m³)");
    }
    const auto section =
        checked(world::readExactSection(
                    matter, {position({0, 0, lowerHeight + gapMeters / 2}), {0.125, 0, 0}, {0, 0.125, 0}, true}),
                "read thin control section at the sphere center height");
    require(section.patches.empty() == (gapMeters > 0), "contact and exact cut disagree about the open gap");
    const auto thickness = upper.upperMeters.coordinateZ - upper.lowerMeters.coordinateZ;
    compare(thickness, thinThickness, 0x1p-31, "realized thickness at planet coordinates (m)");
    std::printf("neighborhood thin layer | gap %.9f m, thickness %.12f m, candidates %zu, occupied area %.9f m²\n",
                gapMeters, thickness, reading.candidates.size(), patch.oppositePoint ? patch.areaSquareMeters : 0);
}
} // namespace

bool checkNeighborhood() {
    try {
        checkNeighborhoodLimits();
        const double affineReference = baseEnergyJoulesPerCubicMeter + amplitude / 3;
        compare(checkAffineBody(false, false), affineReference, energyToleranceJoulesPerCubicMeter,
                "coarse affine mean (J/m³)");
        compare(checkAffineBody(true, false), affineReference, energyToleranceJoulesPerCubicMeter,
                "refined affine mean (J/m³)");
        // Independent area integration: on x + y <= 1, the normalized mean of x² is 1/6.
        const double quadraticReference = baseEnergyJoulesPerCubicMeter + amplitude / 6;
        const double coarseError = checkAffineBody(false, true) - quadraticReference;
        const double fineError = checkAffineBody(true, true) - quadraticReference;
        compare(coarseError, amplitude / 6, energyToleranceJoulesPerCubicMeter, "coarse quadratic error (J/m³)");
        compare(fineError, amplitude / 24, energyToleranceJoulesPerCubicMeter, "refined quadratic error (J/m³)");
        std::printf("neighborhood quadratic | one-sided mean error %.9f -> %.9f J/m³\n", coarseError, fineError);
        checkThinLayer(0);
        checkThinLayer(0.015625);
        return true;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "interaction neighborhood: %s\n", failure.what());
        return false;
    }
}
} // namespace derivean::engine::test::interaction
