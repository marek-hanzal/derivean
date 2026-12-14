#include "AdaptiveExecution.hpp"
#include "AdaptiveInputs.hpp"

#include "calculation-graph/schema/CalculationContext.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter-contact/schema/MatterContactReading.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-query/schema/PointReading.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <format>
#include <optional>
#include <stdexcept>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace {
namespace interval = simulation::interval;
using fixtures::checked;
using fixtures::compare;
using fixtures::require;

constexpr world::SpaceBox wholePair{{0, 0, -1}, {1, 1, 2}};
constexpr world::SpaceBox upperSupport{{0, 0, 0.5}, {1, 1, 2}};

Store::Sample pairSample() {
    using Position = world::Vector3Double;
    const std::array<world::MaterialPointInput, 2> pieces{
        world::MaterialPointInput{
            {{Position{0, 0, 0}, Position{1, 0, 0}, Position{0, 1, 0}, Position{0, 0, 2}}}, {{1, 1}}, 100, {}},
        world::MaterialPointInput{
            {{Position{0, 0, 0}, Position{0, 1, 0}, Position{1, 0, 0}, Position{0, 0, -1}}}, {{1, 1}}, 100, {}},
    };
    return laneSample(checked(world::makeMatterView(pieces, 41, {wholePair, 1, 200}), "assemble substep control"));
}

refinement::RefinementCandidate pairTimeRequest(const simulation::graph::CalculationContext& context,
                                                std::uint32_t rank) {
    auto request = laneTimeRequest(context);
    request.request.tolerance.classRank = rank;
    request.request.region = {upperSupport, wholePair};
    return request;
}

double lateRepairEnergyDensity(const Store::Sample& initial, bool timeFirst) {
    Store store(initial);
    const auto root = interval::rootInterval(initial.matter->fields->revision);
    const auto firstHalf = interval::intervalPart(root, 0, 2).value();
    const auto secondHalf = interval::intervalPart(root, 1, 2).value();
    const auto requests = [&](const auto& matter, const auto& context) {
        std::vector<refinement::RefinementCandidate> requested;
        const auto bounds = interval::intervalBounds(context.interval).value();
        if (!bounds.parent) {
            requested.push_back(pairTimeRequest(context, timeFirst ? 0U : 1U));
        }
        if ((!bounds.parent || bounds.begin == interval::LocalCoordinate{1, 2}) &&
            matter->fields->extents.size() == 2) {
            requested.push_back({
                {"late-space",
                 context.area,
                 secondHalf,
                 {upperSupport, wholePair},
                 {"owner volume", "m³", "late support", timeFirst ? 1U : 0U, 0.25},
                 {refinement::ActivitySource::internalEvolution, 1.0 / 3, true, "prescribed second-half request"},
                 {refinement::RefinementAxis::space, std::nullopt},
                 true},
                {1, 0},
                {},
            });
        }
        return requested;
    };
    const auto flux = [&](const auto& matter, const auto&) {
        refinement::RefinementFluxBatch batch;
        const auto contacts = checked(world::readMatterContacts(matter, 1, wholePair), "read the pair interface");
        for (const auto& patch : contacts.patches) {
            if (patch.oppositePoint) {
                batch.fluxes.push_back({1, *patch.oppositePoint, root, firstHalf, {}, 2});
            }
        }
        return batch;
    };
    WorkQueue queue;
    const auto base = store.read();
    const auto prepared = clock::prepareDayTimeSample(base->time, 2).value();
    auto attempt = engine::refinement::beginRefinementSample(store, base, prepared, root, {requests, flux});
    require(advance(attempt, queue) == execution::ExecutionStatus::committed && attempt.counts.spatialRepairs == 1 &&
                attempt.counts.subdivisions > 0 && store.read()->time.elapsedSeconds == initial.time.elapsedSeconds + 2,
            std::format("late refinement counted {} spatial repairs, {} subdivisions and {} accepted intervals",
                        attempt.counts.spatialRepairs, attempt.counts.subdivisions, attempt.counts.acceptedIntervals));
    const auto occupied = checked(world::readAnalyticVolume(store.read()->matter, {{0, 0, 0}, {1, 1, 2}}),
                                  "integrate the upper tetrahedron after the late repair");
    compare(occupied.internalEnergyJoules, 101, 1e-10, "total first-half heating of the upper tetrahedron in J");
    const auto probe = checked(world::readPosition(store.read()->matter, {0.125, 0.125, 0.125}),
                               "read energy density after the late repair");
    require(probe.sample.has_value(), "late refinement lost the energy probe");
    return probe.sample->internalEnergyJoulesPerCubicMeter;
}

auto beginBudgetSteps(Store& store, engine::refinement::RefinementLimits limits = {}) {
    const auto requests = [](const auto&, const auto& context) {
        return interval::intervalBounds(context.interval).value().parent
                   ? std::vector<refinement::RefinementCandidate>{}
                   : std::vector{pairTimeRequest(context, 0)};
    };
    const auto flux = [](const auto&, const auto& context) {
        return refinement::RefinementFluxBatch{{{0, 1, context.interval, context.interval, {}, 2}}, {}};
    };
    return beginLaneStep(store, {requests, flux}, 2, limits);
}

std::size_t storedBytes(const world::MatterView& matter) {
    return world::materialStorageBytes(*matter->fields) + world::indexStorageBytes(*matter);
}

std::size_t acceptFirstInterval(auto& attempt, Store& store, WorkQueue& queue) {
    const auto base = store.read();
    for (unsigned evaluation = 0; evaluation < 16; ++evaluation) {
        require(advance(attempt, queue, 1) == execution::ExecutionStatus::paused && store.read() == base,
                "physical substep escaped before sample publication");
        if (attempt.counts.acceptedIntervals == 1) {
            require(attempt.working && attempt.working->matter != base->matter,
                    "first substep did not leave a distinct private material view");
            return storedBytes(attempt.working->matter);
        }
    }
    throw std::runtime_error("controlled first substep exceeded its evaluation allowance");
}
} // namespace

void checkSubstepRepair() {
    const auto initial = pairSample();
    const double spaceRankFirst = lateRepairEnergyDensity(initial, false);
    const double timeRankFirst = lateRepairEnergyDensity(initial, true);
    // Area 1/2 m² receives 1 J during the first second. On the unsplit upper tetrahedron,
    // the affine increment integrates to 1 J with zero Z moment, giving (8 − 10 Z) J/m³.
    constexpr double expected = 300 + 8 - 10 * 0.125;
    require(
        std::abs(spaceRankFirst - expected) <= 1e-10 && std::abs(timeRankFirst - expected) <= 1e-10,
        std::format("late repair energy density is {:.17g}/{:.17g} J/m³ for space/time rank first, expected {:.17g}",
                    spaceRankFirst, timeRankFirst, expected));
}

void checkSubstepStateBudget() {
    const auto initial = pairSample();
    WorkQueue queue;
    Store baseline(initial);
    auto unrestricted = beginBudgetSteps(baseline);
    const auto firstBytes = acceptFirstInterval(unrestricted, baseline, queue);
    require(advance(unrestricted, queue) == execution::ExecutionStatus::committed &&
                unrestricted.counts.acceptedIntervals == 2,
            "unrestricted substep budget control did not commit");
    const auto final = baseline.read()->matter;
    const auto projectionEntries = final->fields->extents.size();
    // The base and preceding interval stay live while the next matter and both point arrays coexist.
    const std::size_t minimumBytes =
        storedBytes(initial.matter) + firstBytes + storedBytes(final) +
        projectionEntries * (sizeof(world::MaterialPointInput) + sizeof(simulation::transfer::RefinementFluxPoint));
    engine::refinement::RefinementLimits limits;
    limits.budget.stateBytes = minimumBytes - 1;
    Store limited(initial);
    const auto base = limited.read();
    auto bounded = beginBudgetSteps(limited, limits);
    require(acceptFirstInterval(bounded, limited, queue) == firstBytes, "state cap changed the accepted first substep");
    const auto outcome = execution::executeSample(bounded, queue);
    require(!outcome && outcome.error().reason.contains("state limit") && limited.read() == base &&
                !bounded.published && unrestricted.counts.peakCandidateBytes >= minimumBytes,
            std::format("second substep needs at least {} B, peak reported {} B, cap {} B returned '{}'", minimumBytes,
                        unrestricted.counts.peakCandidateBytes, limits.budget.stateBytes,
                        outcome ? "commit" : outcome.error().reason));
    std::printf("S09e substeps | simultaneous lower bound %zu B, accounted peak %llu B, rejected cap %llu B\n",
                minimumBytes, static_cast<unsigned long long>(unrestricted.counts.peakCandidateBytes),
                static_cast<unsigned long long>(limits.budget.stateBytes));
    checkAdmissionBudget(initial, queue);
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
