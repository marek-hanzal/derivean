#include "motion-accuracy/CheckMotionAccuracy.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "interval/fn/Intervals.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "motion-accuracy/ContactFixture.hpp"
#include "motion-accuracy/fn/MotionAccuracy.hpp"
#include "motion-balance/fn/IntegrateMotion.hpp"
#include "planet-motion-field/fn/StoreMotion.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stop_token>
#include <variant>

namespace derivean::engine::test {
namespace {
using namespace motionAccuracy;
namespace motion = simulation::motion;
namespace clock = simulation::time;
using Store = execution::SampleStore<clock::SampleTime, std::monostate>;

void checkSelection(const world::MatterView& matter, double expectedError = 0.5) {
    const auto selected = inspect(matter, 6);
    require(selected && selected->size() == 1, selected ? "expected one mandatory contact" : selected.error());
    const auto& request = selected->front().request;
    const auto location = request.region.accuracy;
    require(request.mandatory && request.change.axis == simulation::refinement::RefinementAxis::space &&
                location.lowerMeters == world::Vector3Double{3, 0, 0} && location.upperMeters == location.lowerMeters,
            "mechanics missed the shared edge opposite the strongest Fe jump");
    compare(request.evidence.absoluteError.value(), expectedError, "opposite speed / velocity span");
    compare(request.tolerance.maximumAbsoluteError, 0.001, "relative opposing normal speed limit");
    for (const auto point : {0U, 2U}) {
        const auto fraction = [&](std::uint32_t owner) {
            return world::pointComponents(*matter->fields, owner).front().kilograms / 1000;
        };
        compare(std::abs(fraction(point + 1) - fraction(point)), point == 0 ? 0.8 : 0, "Fe jump");
    }
}

Store::View execute(const world::MatterView& matter, std::size_t workers, std::size_t parents = 2) {
    const auto start = clock::deepTimeBoundary(0, 1'441'551'168'000'000).value();
    Store store({matter, start, {}});
    const auto base = store.read();
    const auto prepared = clock::prepareDeepTimeSample(start).value();
    const auto root = simulation::interval::rootInterval(matter->fields->revision);
    WorkQueue queue{workers};
    const auto attempt = [&](std::size_t points, std::uint64_t work) {
        refinement::RefinementLimits limits;
        limits.matter.maximumResultPoints = points;
        limits.budget.work = work;
        return refinement::beginRefinementSample(store, base, prepared, root, {motion::motionAccuracy(points, {})},
                                                 limits);
    };
    const auto capacity = matter->fields->extents.size() + parents;
    auto shortInventory = attempt(capacity - 1, 4096);
    const auto rejected = execution::executeSample(shortInventory, queue);
    require(!rejected && rejected.error().reason.contains("point budget") && store.read() == base,
            "exhausted contact capacity advanced the sample or lost the reason");
    auto shortWork = attempt(capacity, 1);
    require(!execution::executeSample(shortWork, queue) && store.read() == base, "underfunded remap published");
    auto trial = attempt(capacity, 4096);
    const auto result = execution::executeSample(trial, queue);
    require(result == execution::ExecutionStatus::committed && trial.counts.spatialRepairs == 1 &&
                trial.counts.refinedParents == parents && trial.counts.acceptedIntervals == 1 &&
                trial.published == store.read() && trial.published->time == prepared.after,
            result ? "invalid contact repair counts or time" : result.error().reason);
    return trial.published;
}

void checkPatches(const world::MatterView& matter, bool deformed = false) {
    const auto& fields = *matter->fields;
    const auto remaining = inspect(matter, fields.extents.size());
    require(remaining && remaining->empty(), "a resolved contact asked to split again");
    const auto transported = motion::transferMotion(matter);
    require(transported.has_value(), "motion transfer rejected a conforming subdivision");
    double opening = 0;
    double closing = 0;
    for (const auto point : {2U, 4U}) {
        const auto contacts = world::readMatterContacts(*transported, point, matter->layout.coverage).value();
        for (const auto& patch : contacts.patches) {
            if (patch.oppositePoint == 3 || patch.oppositePoint == 5) {
                const auto difference = world::subtractVectors(*patch.ownerState.velocityMetersPerSecond,
                                                               *patch.oppositeState->velocityMetersPerSecond);
                const auto rate = world::computeDotProduct(difference, patch.outwardUnitNormal);
                // Integral of 2(x−3) over each half triangle is ±1/3 m³/s, with no cancellation before the check.
                opening += std::max(-rate, 0.0) * patch.areaSquareMeters;
                closing += std::max(rate, 0.0) * patch.areaSquareMeters;
            }
        }
    }
    compare(opening, 1. / 3, "resolved opening m³/s", 1e-14);
    compare(closing, 1. / 3, "resolved closing m³/s", 1e-14);
    if (deformed) {
        return;
    }
    const auto integrals = motion::integrateMotion(*(*transported)->fields).value();
    // E[(x−3)²] = 1/10 m² in the moving tetrahedron. Resolve its shear even though total momentum is zero.
    compare(integrals.kineticEnergyJoules, 200, "kinetic J", 1e-11);
    const auto angular = integrals.angularMomentumKilogramSquareMetersPerSecond;
    compare(angular.coordinateY, -200, "angular momentum y kg m²/s", 1e-11);
    compare(std::hypot(angular.coordinateX, angular.coordinateZ), 0, "angular momentum xz kg m²/s", 1e-11);
    for (const auto point : {2U, 3U}) {
        const auto child = point + 2;
        compare(world::pointProperties(fields, point).massKilograms +
                    world::pointProperties(fields, child).massKilograms,
                1000, "parent kg");
        compare(fields.internalEnergyJoules[point] + fields.internalEnergyJoules[child], 3e9, "parent J");
        compare(fields.momentumKilogramMetersPerSecond[point].coordinateZ +
                    fields.momentumKilogramMetersPerSecond[child].coordinateZ,
                0, "parent z momentum kg m/s");
    }
}

void checkBentEdge(const world::MatterView& refined) {
    auto extents = refined->fields->extents;
    std::size_t count = 0;
    for (auto& extent : extents) {
        for (auto& corner : extent.cornersMeters) {
            if (corner == world::Vector3Double{3, 0, 0}) {
                corner.coordinateZ += 0.0625;
                ++count;
            }
        }
    }
    require(count == 4, "the inserted node was not common to all contact children");
    const auto velocities = motion::motionVelocities(*refined->fields).value();
    const auto bent = motion::storeMotion(*refined->fields, 9, extents, velocities, {}, refined->layout);
    require(bent.has_value(), "bending the material edge created an overlap");
    checkPatches(*bent, true);
}

void checkSharedEdge() {
    auto points = contactPairs();
    points.push_back(wedge(3, 0.75, 300));
    points.back().extent.cornersMeters[2].coordinateY = -1;
    points.back().fieldGradients.push_back({world::MaterialFieldQuantity::momentumY, 0, {8000, 0, 0}});
    const auto initial = assemble(points);
    require(inspect(initial, 8).value().size() == 1, "two contacts required the same edge twice");
    require(inspect(execute(initial, 1, 3)->matter, 8).value().empty(), "a shared edge left unresolved contacts");
}

void checkLimit() {
    auto points = contactPairs();
    points[2].fieldGradients.front().derivativePerMeter.coordinateX = 2e6;
    for (const auto offset : {-1, 0, 1}) {
        // The two extreme speeds are −1 and 999 m/s at equality. Changing momentum by 1 kg m/s moves
        // their common offset by 0.001 m/s without changing the 1000 m/s span.
        points[2].momentumKilogramMetersPerSecond.coordinateZ = 499000 + offset;
        const auto requests = inspect(assemble(points), 6).value();
        require(requests.empty() == (offset >= 0), "contact error threshold selected the wrong side");
    }
}

void checkUnresolvedRetry() {
    auto points = contactPairs();
    points[2].momentumKilogramMetersPerSecond.coordinateZ = 1000;
    const auto start = clock::enterDayTime(clock::deepTimeBoundary(1, 1).value()).value();
    Store store({assemble(points), start, {}});
    const auto base = store.read();
    const auto prepared = clock::prepareDayTimeSample(start, 1).value();
    const auto root = simulation::interval::rootInterval(base->matter->fields->revision);
    refinement::RefinementLimits limits;
    limits.matter.maximumResultPoints = 6;
    auto trial =
        refinement::beginRefinementSample(store, base, prepared, root, {motion::motionAccuracy(6, {})}, limits);
    WorkQueue queue;
    const auto result = execution::executeSample(trial, queue);
    require(!result && result.error().reason.contains("point budget") && trial.counts.spatialRepairs == 1 &&
                !trial.published && store.read() == base,
            result ? "accepted unresolved detail after the first cut" : result.error().reason);
}

void checkControls() {
    auto points = contactPairs();
    std::ranges::reverse(points);
    const auto reversed = inspect(assemble(points), 6).value();
    require(reversed.size() == 1 && reversed.front().request.region.accuracy.lowerMeters.coordinateX == 3,
            "owner order changed the selected site");
    points = contactPairs();
    for (const auto point : {2U, 3U}) {
        // The exact midpoint 3 + 2⁻⁵² m rounds to 3 m on the edge. Both owners must use that same point.
        points[point].extent.cornersMeters.front().coordinateX = std::nextafter(2.0, 3.0);
    }
    checkSelection(assemble(points), std::nextafter(0.5, 0.0));
    points[2].fieldGradients.clear();
    require(inspect(assemble(points), 4).value().empty(), "iron jump alone triggered a contact refinement");
    points = contactPairs();
    for (auto& vertex : points[3].extent.cornersMeters) {
        vertex.coordinateZ += 0.125;
    }
    require(inspect(assemble(points), 4).value().empty(), "a velocity difference crossed a vacuum gap");
    points = contactPairs();
    points[3].extent.cornersMeters.front().coordinateX = 3;
    require(inspect(assemble(points), 4).value().empty(), "an exposed half face contributed to mixed motion");
    points = contactPairs();
    points[2].fieldGradients.front().quantity = world::MaterialFieldQuantity::momentumX;
    require(inspect(assemble(points), 4).value().empty(), "tangential slip selected a normal contact");
    points = contactPairs();
    points[2].momentumKilogramMetersPerSecond.coordinateZ = 2000;
    require(inspect(assemble(points), 4).value().empty(), "one-sign normal motion selected a mixed contact");
    points = contactPairs();
    for (auto& owner : points) {
        owner.momentumKilogramMetersPerSecond = {512000, 32000, -256000};
    }
    checkSelection(assemble(points));
    points[3].momentumKilogramMetersPerSecond.coordinateX += 1e9;
    checkSelection(assemble(points));
    points[3].extent.cornersMeters.back().coordinateZ = 3;
    const auto incompatible = inspect(assemble(points), 12);
    require(!incompatible && incompatible.error().contains("cannot share"), "accepted an unmatched edge bisection");
    std::stop_source stop;
    stop.request_stop();
    require(!inspect(assemble(points), 6, stop.get_token()), "cancelled contact scan succeeded");
}
} // namespace

bool checkMotionAccuracy() try {
    const auto matter = motionAccuracy::assemble(motionAccuracy::contactPairs());
    checkSelection(matter);
    const auto refined = execute(matter, 1);
    checkPatches(refined->matter);
    checkBentEdge(refined->matter);
    checkSharedEdge();
    checkLimit();
    checkUnresolvedRetry();
    const auto replay = execute(matter, 2);
    const auto& original = *refined->matter->fields;
    const auto& repeat = *replay->matter->fields;
    compareMatter(original, repeat);
    for (std::uint32_t point = 0; point < original.extents.size(); ++point) {
        const auto quantity = world::MaterialFieldQuantity::momentumZ;
        require(fieldGradient(world::pointFieldGradients(original, point), quantity) ==
                    fieldGradient(world::pointFieldGradients(repeat, point), quantity),
                "worker count changed an affine coefficient");
    }
    require(refined->time == replay->time && refined->matter->fields->revision == 8,
            "worker count changed the refinement clock");
    checkControls();
    std::puts("S10 motion accuracy | opposing normal speeds at x=3 m, Fe jump at x=-3 m, S03 rollback and retry PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S10 motion accuracy failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
