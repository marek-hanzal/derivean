#include "ThermalCycle.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "matter/fn/MaterialTotals.hpp"

namespace derivean::engine::test::cycle {
namespace {
constexpr double excessJoules = 1e15;

void checkFailure(Store& store, WorkQueue& queue, const PointLaws& laws, double pulse, double excess,
                  bool invalidProjection, std::string_view expectedNode, std::string_view reason,
                  std::string_view detail = {}) {
    const auto before = store.read();
    std::optional<world::ComponentMass> observation;
    auto attempt = beginPulse(store, laws, pulse, observation, excess, invalidProjection);
    const auto result = execution::executeSample(attempt, queue);
    require(!result && store.read() == before && !attempt.published && !attempt.working,
            "rejected transfer exposed a new revision or working state");
    const auto& failure = result.error();
    require(failure.occurrence.interval && failure.occurrence.node < CycleGraph::plan.nodes.size() &&
                CycleGraph::plan.nodes[failure.occurrence.node].name == expectedNode &&
                failure.reason.contains(reason) && failure.reason.contains(detail) && failure.reason.contains(" m^3") &&
                failure.reason.contains(" J") && failure.reason.contains(" kg") &&
                observation.has_value() == invalidProjection,
            std::format("expected {} at {}, got {}", reason, expectedNode, failure.reason));
}

// Shift the accounting origin of a 1 kg inventory. Only the withdrawal budget is under test here.
void checkSignedBudget() {
    PointLaws laws{{material::ironLaw()}};
    auto& iron = laws.value.front();
    iron.minimumSpecificInternalEnergyJoulesPerKilogram = -100;
    const auto position = interval::bindPosition(interval::rootInterval(1), {1, 1}).value();
    const PointStocks stocks{{{0, {{{iron.component, 1}}, -80, {}}}, {1, {{{iron.component, 1}}, -20, {}}}}};
    const OccupiedVolumes volumes{{0.001, 0.001}};
    const auto budget = [&](double joules) {
        return settlePointTransfers(laws, volumes, stocks, PointTransfers{{{1, position, 0, 1, {{}, joules}}}});
    };
    const auto [accepted, decision] = budget(20);
    require(decision.value.action == CalculationAction::accept, decision.value.reason);
    compare(accepted.value.stocks.at(0).amount.internalEnergyJoules, -100, "signed withdrawal limit J");
    compare(accepted.value.stocks.at(1).amount.internalEnergyJoules, 0, "signed incoming energy J");
    const auto [rejected, refusal] = budget(21);
    require(refusal.value.action == CalculationAction::reject && rejected.value.stocks.empty() &&
                refusal.value.reason.contains("overdrawn"),
            "excessive signed debit did not fail");
    const std::array remaining{world::ComponentMass{iron.component, 0.25}};
    compare(minimumEnergyJoules(laws, remaining).value(), -25, "remaining mass bound J");
    require(!minimumEnergyJoules({}, remaining), "missing component law supplied a withdrawal limit");
}
} // namespace

void checkFailures(const ThermalFrame& initial) {
    const PointLaws laws{{material::ironLaw()}};
    Store store{{initial.matter, startTime(clock::TimeMode::DayTime), {}}};
    const auto original = store.read();
    WorkQueue queue{2};
    const auto pulse = pulseJoules(initial);
    const auto& fields = *initial.matter->fields;
    const auto failed = material::recoverFromVolumeAndEnergy(
        world::pointComponents(fields, firstCoverPoint), laws.value, pointVolumeCubicMeters,
        fields.internalEnergyJoules.at(firstCoverPoint) + excessJoules);
    require(!failed && failed.error().failure == material::ThermodynamicFailure::unsupportedState &&
                !failed.error().reason.empty(),
            "out-of-coverage control must report an unsupported state");
    checkFailure(store, queue, laws, pulse, excessJoules, false, "settledThermodynamics", "point 12 volume",
                 failed.error().reason);
    checkFailure(store, queue, laws, pulse, 0, true, "pointBalance", "point 17 volume", "4294967295");
    checkFailure(store, queue, laws, excessJoules, 0, false, "pointBalance", "overdrawn");
    checkFailure(store, queue, {}, pulse, 0, false, "initialThermodynamics", "point 0 volume");
    require(store.read() == original, "failure changed committed matter, continuation or clock");
    const auto retried = advance(store, queue, laws, pulse);
    require(retried.matter->fields->revision == fields.revision + 1, "failed attempt consumed a revision");

    auto unknown = std::make_shared<world::MaterialFields>(fields);
    unknown->components.back().component = std::numeric_limits<std::uint32_t>::max();
    const auto rejected = readThermodynamics(laws, unknown);
    require(!rejected && rejected.error().contains("point 17") && rejected.error().contains("4294967295") &&
                !stateAt(initial.readings, unknown, 0),
            "invalid last point leaked a partial or stale reading");
}

void checkTransfers(const ThermalFrame& initial) {
    checkSignedBudget();
    const PointLaws laws{{material::ironLaw()}};
    const auto& fields = *initial.matter->fields;
    const auto copy = [&](std::size_t point) {
        const auto components = world::pointComponents(fields, point);
        return world::MaterialPointInput{fields.extents.at(point),
                                         {components.begin(), components.end()},
                                         fields.internalEnergyJoules.at(point),
                                         fields.momentumKilogramMetersPerSecond.at(point)};
    };
    std::array points{copy(0), copy(firstHeatedPoint)};
    const auto volumes = occupiedVolumes(points);
    const auto stocks = pointStocks(points);
    const auto root = interval::rootInterval(2);
    const auto middle = interval::bindPosition(root, {1, 2}).value();
    const auto end = interval::bindPosition(root, {1, 1}).value();

    auto swapped = stocks;
    std::swap(swapped.value[0], swapped.value[1]);
    const auto [misdirected, mismatch] =
        settlePointTransfers(laws, volumes, swapped, PointTransfers{{{1, end, 0, 1, {{}, excessJoules}}}});
    require(mismatch.value.action == CalculationAction::reject && misdirected.value.stocks.empty() &&
                mismatch.value.reason.contains("stock area 1 does not match point 0") &&
                !mismatch.value.reason.contains("initial point 0"),
            "swapped stocks were used to diagnose an overdraft");

    auto outside = stocks;
    outside.value.back().area = 5;
    const auto [invalid, unknown] =
        settlePointTransfers(laws, volumes, outside, PointTransfers{{{1, end, transfer::externalArea, 5, {{}, 1}}}});
    require(unknown.value.action == CalculationAction::reject && invalid.value.stocks.empty() &&
                unknown.value.reason.contains("stock area 5 does not match point 1"),
            "transfer accepted an area outside the point inventory");

    // The second request would undo the unsupported intermediate state exactly in real arithmetic.
    const PointTransfers hidden{{{1, middle, transfer::externalArea, 1, {{}, excessJoules}},
                                 {2, end, 1, transfer::externalArea, {{}, excessJoules}}}};
    const auto [discarded, refusal] = settlePointTransfers(laws, volumes, stocks, hidden);
    require(refusal.value.action == CalculationAction::reject && refusal.value.reason.contains("point 1 volume") &&
                refusal.value.reason.contains("unsupported state") && discarded.value.stocks.empty(),
            "a later transfer hid an invalid intermediate state");

    const double moved = points[0].components.front().kilograms / 8192;
    const transfer::TransferAmount parcel{
        {{material::ironComponent, moved}}, points[0].internalEnergyJoules / 8192, {}};
    const PointTransfers requests{{{1, end, 0, 1, parcel}}};
    const auto [settlement, decision] = settlePointTransfers(laws, volumes, stocks, requests);
    require(decision.value.action == CalculationAction::accept, decision.value.reason);
    const auto [after, validity] = evaluateAfterTransfer(laws, volumes, settlement);
    require(validity.value.action == CalculationAction::accept && after.value, validity.value.reason);
    require(projectSettlement(settlement, points).has_value() && validateCandidate(laws, points).has_value(),
            "mass parcel rejected at projection");
    for (std::size_t point = 0; point < points.size(); ++point) {
        const auto mass = stocks.value[point].amount.components.front().kilograms + (point == 0 ? -moved : moved);
        compare(world::componentMassKilograms(points[point].components), mass, "mass after material transfer kg");
        compare(after.value->at(point).densityKilogramsPerCubicMeter, mass / pointVolumeCubicMeters,
                "density after material transfer kg/m^3");
    }
}
} // namespace derivean::engine::test::cycle
