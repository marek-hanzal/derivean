#include "SpatialFixture.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Placement.hpp"
#include "world-fracture/fn/FaultSection.hpp"
#include "world-grid/fn/Panel.hpp"
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace spatial;

constexpr FaultSection slipped{{{}, axes}, 8., 6., 2., 2., -2.};
constexpr Quaternion rotation{.75, {.25, -.5, .125}};
constexpr double invalid = std::numeric_limits<double>::quiet_NaN();

void checkVector(int& failures, const char* label, Vector3Double actual, Vector3Double expected,
                 double tolerance = 1.e-14) {
    requireSimulationNear(failures, label, computeVectorLength(subtractVectors(actual, expected)), 0., tolerance, "m");
}

void finiteWalls(int& failures) {
    const auto geometry = faultGeometry(slipped).value();
    checkVector(failures, "First upper start", geometry.first.topStartMeters, {-1., -5., 1.});
    checkVector(failures, "First upper end", geometry.first.topEndMeters, {-1., 3., 1.});
    checkVector(failures, "First lower start", geometry.first.bottomStartMeters, {-1., -5., -5.});
    checkVector(failures, "First lower end", geometry.first.bottomEndMeters, {-1., 3., -5.});
    checkVector(failures, "Second upper start", geometry.second.topStartMeters, {1., -3., -1.});
    checkVector(failures, "Second upper end", geometry.second.topEndMeters, {1., 5., -1.});
    checkVector(failures, "Second lower start", geometry.second.bottomStartMeters, {1., -3., -7.});
    checkVector(failures, "Second lower end", geometry.second.bottomEndMeters, {1., 5., -7.});

    // Facing intervals are (-3,3) along strike and (-5,-1) vertically. All inputs are exact binary fractions.
    requireSimulationNear(failures, "Opposed rectangles", geometry.overlapSquareMeters, 24., 1.e-14, "m^2");
    requireSimulationNear(failures, "Opening only over overlap", geometry.openingCubicMeters, 48., 1.e-14, "m^3");
    const auto clearance = faultClearance(slipped, {.25, 2., -4.}).value();
    requireSimulationNear(failures, "Normal distance from first", clearance.firstMeters.value(), 1.25, 1.e-14, "m");
    requireSimulationNear(failures, "Normal distance from second", clearance.secondMeters.value(), .75, 1.e-14, "m");
    requireSimulationCondition(failures, clearance.insideOpening, "Between the facing walls");
    const auto opened = faultGeometry({slipped.frame, 8., 6., 2.}).value();
    requireSimulationNear(failures, "Pure opening spans the full cut", opened.openingCubicMeters, 96., 1.e-14, "m^3");
    for (double sign : {-1., 1.}) {
        const auto beside = faultClearance(slipped, {0., sign * 4., -3.}).value();
        const auto beyond = faultClearance(slipped, {sign * 1.25, 0., -3.}).value();
        requireSimulationCondition(failures,
                                   !beside.insideOpening && beside.firstMeters.has_value() == (sign < 0.) &&
                                       beside.secondMeters.has_value() == (sign > 0.) && !beyond.insideOpening &&
                                       std::min(beyond.firstMeters.value(), beyond.secondMeters.value()) == -.25,
                                   "An absent projection differs from a point behind a wall");
        for (const Vector3Double point : {Vector3Double{sign, 0., -3.},
                                          {0., sign * 3., -3.},
                                          {0., 0., -3. + sign * 2.},
                                          {0., 0., -3. + sign * 3.}}) {
            requireSimulationCondition(failures, !faultClearance(slipped, point).value().insideOpening,
                                       "Faces, rims and the exposed vertical strip are outside");
        }
        auto moved = slipped;
        moved.strikeSlipMeters = sign * moved.lengthMeters;
        requireSimulationCondition(failures,
                                   faultGeometry(moved).value().overlapSquareMeters == 0. &&
                                       !faultClearance(moved, {0., 0., -3.}).value().insideOpening,
                                   "Line contact cannot bound a volume");
        moved.strikeSlipMeters = 0.;
        moved.verticalSlipMeters = sign * (moved.depthMeters + .5);
        requireSimulationCondition(failures, faultGeometry(moved).value().openingCubicMeters == 0.,
                                   "Disjoint vertical spans");
    }
}

void invalidSections(int& failures) {
    const auto reject = [&](FaultSection section) {
        requireSimulationCondition(
            failures, !validFaultSection(section) && !faultGeometry(section) && !faultClearance(section, {}),
            "Reject a malformed cut");
    };
    reject({slipped.frame, 0., 1.});
    reject({slipped.frame, 1., -2.});
    reject({slipped.frame, 1., 1., -.01});
    reject({slipped.frame, 1., 1., 0., invalid});
    reject({slipped.frame, 1., 1., 0., 0., std::numeric_limits<double>::infinity()});
    auto section = slipped;
    for (const Vector3Double direction : {Vector3Double{0., -1., 0.}, {0., 2., 0.}, axes[0], {0., invalid, 0.}}) {
        section.frame.axes[1] = direction;
        reject(section);
    }
    reject({{{invalid, 0., 0.}, axes}, 1., 1.});
    requireSimulationCondition(failures, !faultClearance(slipped, {invalid, 0., 0.}), "Reject invalid probe");
}

void contactMotion(int& failures) {
    // The area vector has length 5 m^2. The curved surface measures 6 m^2.
    const std::array displacements{Vector3Double{3., 4., 1.}, Vector3Double{1., 8., 4.}};
    const auto turn = bodyFrame({}, unitRotation(rotation).value());
    for (const auto& frame : {MaterialFrame{{}, axes}, turn}) {
        const auto area = planetVector(frame, {3., 4., 0.});
        const std::array moved{planetVector(frame, displacements[0]), planetVector(frame, displacements[1])};
        const auto motion = resolveContactMotion({0, 1, 6., area}, moved).value();
        const auto reverse = resolveContactMotion({1, 0, 6., scaleVector(area, -1.)}, moved).value();
        requireSimulationNear(failures, "Rotated opening", motion.normalDisplacementMeters, 2., 1.e-14, "m");
        requireSimulationNear(failures, "Opposite observer", reverse.normalDisplacementMeters, 2., 1.e-14, "m");
        checkVector(failures, "Tangent in shared coordinates", localVector(frame, motion.tangentialDisplacementMeters),
                    {-3.2, 2.4, 3.});
        checkVector(failures, "Reverse slip", reverse.tangentialDisplacementMeters,
                    scaleVector(motion.tangentialDisplacementMeters, -1.));
        const auto normal = scaleVector(motion.normal, motion.normalDisplacementMeters);
        checkVector(failures, "Recover jump", addVectors(normal, motion.tangentialDisplacementMeters),
                    subtractVectors(moved[1], moved[0]));
    }
    const MaterialContact contact{0, 1, 1., axes[0]};
    const auto tiny = resolveContactMotion({0, 1, 1.e-161, {2.e-162, 2.e-162, 0.}}, displacements).value();
    requireSimulationNear(failures, "Unit direction despite underflow when squaring the area vector",
                          computeVectorLength(tiny.normal), 1., 1.e-14, "ratio");
    const auto carried = resolveContactMotion(contact, std::array{displacements[1], displacements[1]}).value();
    const double slip = computeVectorLengthSquared(carried.tangentialDisplacementMeters);
    requireSimulationCondition(failures, carried.normalDisplacementMeters == 0. && slip == 0., "Rigid translation");
    requireSimulationCondition(
        failures,
        !resolveContactMotion({0, 1, 0., axes[0]}, displacements) &&
            !resolveContactMotion({0, 1, 1., {}}, displacements) &&
            !resolveContactMotion({1, 1, 1., axes[0]}, displacements) &&
            !resolveContactMotion({0, 2, 1., axes[0]}, displacements) &&
            !resolveContactMotion({0, 1, 1., {0., invalid, 0.}}, displacements) &&
            !resolveContactMotion(contact, std::array{Vector3Double{}, Vector3Double{invalid, 0., 0.}}),
        "Require two available sides, positive area, a direction and finite motion");
}

void projectionPrecision(int& failures) {
    const auto frame = bodyFrame({}, unitRotation(rotation).value());
    auto section = slipped;
    for (unsigned transfer = 0; transfer < 256; ++transfer) {
        section = localFaultSection(frame, planetFaultSection(frame, section));
    }
    requireSimulationCondition(failures, validFaultSection(section), "Repeated changes of frame retain a rigid basis");
    checkVector(failures, "Corner after 256 transfers", faultGeometry(section).value().first.topStartMeters,
                {-1., -5., 1.}, 256. * 8. * projectionRoundoff);

    // Translation along up cannot reduce normal precision in an axis-aligned cut.
    const FaultSection narrow{{{0., 0., radius}, axes}, 1., 1., 1.e-8};
    const auto center = faultClearance(narrow, {0., 0., radius - .5}).value();
    requireSimulationCondition(failures,
                               center.insideOpening && center.firstMeters == 5.e-9 && center.secondMeters == 5.e-9,
                               "A large perpendicular translation preserves a small resolved clearance");
}

void carriedWalls(int& failures) {
    auto inventory = stock();
    constexpr PartIdentity first{8, 1}, second{8, 2};
    const auto part = [](double across, double mass) {
        return MovingPart{{portion(middle, mass, 2. * mass)}, {{across, 0., -.5}, axes, {}, {{{}, 1., {{0}}}}}, {}, {}};
    };
    requireSimulationCondition(failures,
                               assignMaterial(inventory, middle, {}) && assignPart(inventory, first, part(-.5, 2.)) &&
                                   assignPart(inventory, second, part(.5, 3.)),
                               "Touching unit cubes");
    const auto left = portionAt(inventory, {first, 0});
    const auto right = portionAt(inventory, {second, 0});
    const auto sample = sampleMaterial(inventory, {}, {{0., 0., -.5}, axes, .5}).value();
    std::array<Vector3Double, 2> displacements{};
    for (std::size_t index = 0; index < displacements.size(); ++index) {
        const auto owner = sample.shares.at(index).region.owners.at(0);
        displacements[index].coordinateX = owner == PortionAddress{first, 0} ? .125 : -.125;
    }
    const auto approach = resolveContactMotion(sample.contacts.at(0), displacements).value();
    requireSimulationNear(failures, "Actual contact orientation", approach.normalDisplacementMeters, -.25, 1.e-14, "m");

    const auto checkOwners = [&](const FaultSection& section) {
        const auto geometry = faultGeometry(section).value();
        const auto inside = [&](const FaultWall& face, double direction) {
            const auto center = scaleVector(addVectors(face.topStartMeters, face.bottomEndMeters), .5);
            return materialAtPoint(inventory, addVectors(center, scaleVector(section.frame.axes[0], direction * .5)));
        };
        requireSimulationCondition(failures,
                                   inside(geometry.first, -1.).owners == std::vector{PortionAddress{first, 0}} &&
                                       inside(geometry.second, 1.).owners == std::vector{PortionAddress{second, 0}},
                                   "Both faces follow their rock");
        for (const auto identity : {first, second}) {
            const auto& original = identity == first ? left : right;
            const auto current = portionAt(inventory, {identity, 0});
            requireSimulationCondition(
                failures,
                current.identifier == original.identifier && current.balance == original.balance &&
                    portionSupportCubicMeters(inventory, {identity, 0}) == 1. && inventory.movingParts.size() == 2,
                "Same owner, support and exact mass and energy counts");
        }
    };
    FaultSection section{{{}, axes}, 1., 1.};
    checkOwners(section);
    for (const double opening : {.5, 0., .5}) {
        section.openingMeters = opening;
        section.strikeSlipMeters = .5;
        section.verticalSlipMeters = -.25;
        requireSimulationCondition(failures,
                                   placePart(inventory, first, {-.5 - opening * .5, -.25, -.375}, {}) &&
                                       placePart(inventory, second, {.5 + opening * .5, .25, -.625}, {}),
                                   "Open, clamp and reopen after slip");
        checkOwners(section);
        requireSimulationNear(failures, "No automatic void on shear", faultGeometry(section).value().openingCubicMeters,
                              .375 * opening, 1.e-14, "m^3");
        constexpr Vector3Double center{0., 0., -.5};
        const bool empty = materialAtPoint(inventory, center).state == MaterialState::Empty;
        const bool inside = faultClearance(section, center).value().insideOpening;
        requireSimulationCondition(failures, empty == inside && inside == (opening > 0.), "Gap matches the cubes");
    }
    const auto carried = localFaultSection(ownerFrame(inventory, first), section);
    const Vector3Double seam{.6 * radius, .6 * radius, 0.};
    const auto crossing = intersectCube(*inventory.grid, {}, {seam, axes, 6.}).value();
    for (const auto& root : crossing.parts) {
        requireSimulationCondition(failures, assignMaterial(inventory, root.address, {}), "Free space at panel seam");
    }
    const auto target = bodyFrame(seam, unitRotation(rotation).value());
    requireSimulationCondition(failures,
                               placePart(inventory, first, planetPosition(target, {-.75, -.25, -.375}), rotation) &&
                                   placePart(inventory, second, planetPosition(target, {.75, .25, -.625}), rotation),
                               "Rotate and carry both sides");
    const auto placed = planetFaultSection(ownerFrame(inventory, first), carried);
    checkOwners(placed);
    const auto source = crossing.parts.front().address;
    const auto destination = crossing.parts.back().address;
    requireSimulationCondition(failures, source.block != destination.block, "Two actual panel frames");
    const auto sourceFrame = ownerFrame(inventory, source);
    const auto destinationFrame = ownerFrame(inventory, destination);
    const auto stored = localFaultSection(sourceFrame, placed);
    const auto transferred = localFaultSection(destinationFrame, planetFaultSection(sourceFrame, stored));
    const auto restored = planetFaultSection(destinationFrame, transferred);
    checkOwners(restored);
    // Allow 16 binary64 epsilons over the 6000 km fixture radius for the coordinate round trips.
    const auto geometry = faultGeometry(restored).value();
    checkVector(failures, "First face across seam", geometry.first.topEndMeters,
                planetPosition(target, {-.25, .25, .125}), projectionRoundoff * radius);
    checkVector(failures, "Second face across seam", geometry.second.bottomStartMeters,
                planetPosition(target, {.25, -.25, -1.125}), projectionRoundoff * radius);
    requireSimulationCondition(
        failures,
        geometry.openingCubicMeters == .1875 &&
            faultClearance(restored, planetPosition(target, {0., 0., -.5})).value().insideOpening &&
            !faultClearance(restored, planetPosition(target, {.25, 0., -.5})).value().insideOpening,
        "Transfer preserves the opening and excludes a point on the rotated wall");
}
} // namespace

int runFractureSectionTests() {
    int failures = 0;
    finiteWalls(failures);
    invalidSections(failures);
    contactMotion(failures);
    projectionPrecision(failures);
    carriedWalls(failures);
    return failures;
}
} // namespace derivean::simulation::test
