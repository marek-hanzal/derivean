#include "motion-accuracy/CheckMotionAccuracy.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "motion-accuracy/ContactFixture.hpp"
#include "motion-accuracy/fn/MotionAccuracy.hpp"
#include "planet-motion-field/fn/StoreMotion.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <array>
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

auto inspect(const world::MatterView& matter, std::size_t capacity, std::stop_token cancellation = {}) {
    const auto root = simulation::interval::rootInterval(matter->fields->revision);
    return motion::motionAccuracy(capacity, cancellation)(matter, {1, root, {19, 1}, 0});
}

void checkSelection(const world::MatterView& matter) {
    const auto selected = inspect(matter, 6);
    require(selected && selected->size() == 1, selected ? "expected one mandatory contact" : selected.error());
    const auto& request = selected->front().request;
    const auto location = request.region.accuracy;
    require(request.mandatory && request.change.axis == simulation::refinement::RefinementAxis::space &&
                location.lowerMeters == world::Vector3Double{3, 0, 0} && location.upperMeters == location.lowerMeters,
            "mechanics missed the shared edge opposite the strongest Fe jump");
    compare(request.evidence.absoluteError.value(), 0.5, "opposite speed / velocity span");
    const auto& fields = *matter->fields;
    for (const auto point : {0U, 2U}) {
        const auto fraction = [&](std::uint32_t owner) {
            return world::pointComponents(fields, owner).front().kilograms / 1000;
        };
        compare(std::abs(fraction(point + 1) - fraction(point)), point == 0 ? 0.8 : 0, "Fe jump");
    }
}

Store::View execute(const world::MatterView& matter, std::size_t workers) {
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
    auto shortInventory = attempt(5, 4096);
    const auto rejected = execution::executeSample(shortInventory, queue);
    require(!rejected && rejected.error().reason.contains("point budget") && store.read() == base,
            "exhausted contact capacity advanced the sample or lost the reason");
    auto shortWork = attempt(6, 1);
    require(!execution::executeSample(shortWork, queue) && store.read() == base, "underfunded remap published");
    auto trial = attempt(6, 4096);
    const auto result = execution::executeSample(trial, queue);
    require(result == execution::ExecutionStatus::committed && trial.counts.spatialRepairs == 1 &&
                trial.counts.refinedParents == 2 && trial.counts.acceptedIntervals == 1 &&
                trial.published == store.read() && trial.published->time == prepared.after,
            result ? "invalid contact repair counts or time" : result.error().reason);
    return trial.published;
}

void checkPatches(const world::MatterView& matter) {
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
                const auto rate = patch.ownerState.velocityMetersPerSecond->coordinateZ;
                // Integral of 2(x−3) over each half triangle is ±1/3 m³/s, with no cancellation before the check.
                opening += std::max(-rate, 0.0) * patch.areaSquareMeters;
                closing += std::max(rate, 0.0) * patch.areaSquareMeters;
            }
        }
    }
    compare(opening, 1. / 3, "resolved opening m³/s", 1e-14);
    compare(closing, 1. / 3, "resolved closing m³/s", 1e-14);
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

void checkControls() {
    auto points = contactPairs();
    points[2].fieldGradients.clear();
    require(inspect(assemble(points), 4).value().empty(), "iron jump alone triggered a contact refinement");
    points = contactPairs();
    for (auto& vertex : points[3].extent.cornersMeters) {
        vertex.coordinateZ += 0.125;
    }
    require(inspect(assemble(points), 4).value().empty(), "a velocity difference crossed a vacuum gap");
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
    const auto replay = execute(matter, 2);
    compareMatter(*refined->matter->fields, *replay->matter->fields);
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
