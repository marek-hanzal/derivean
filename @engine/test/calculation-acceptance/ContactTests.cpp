#include "CompletionOrder.hpp"
#include "StockControl.hpp"
#include "calculation-samples/ShortEvent.hpp"

namespace derivean::engine::test::contacts {
namespace {
// Translate one finite S01 point along the momentum axis. Empty ports have a destination extent but no material.
auto contactVolumes() {
    std::array<world::MaterialVolume, 3> extents{};
    const auto source = simulation::test::separatedLayers().front().extent;
    for (std::size_t region = 0; region < extents.size(); ++region) {
        extents[region] = source;
        for (auto& corner : extents[region].cornersMeters) {
            corner.coordinateX += static_cast<double>(region) - 1;
        }
    }
    return extents;
}

void checkMass(const world::MaterialFields& fields, const transfer::TransferSettlement& settlement, bool simultaneous) {
    const auto& center = amountAt(settlement.stocks, 1);
    compare(world::componentMassKilograms(center.components), 0, "source kg");
    compare(center.internalEnergyJoules, 0, "source J");
    require(center.momentumKilogramMetersPerSecond == world::Vector3Double{} && fields.extents.size() == 2,
            "empty center retained momentum or matter");
    const auto expected = simultaneous ? std::array{350.0, 250.0} : std::array{400.0, 200.0};
    double totalJoules = 0;
    for (std::size_t recipient = 0; recipient < 2; ++recipient) {
        const auto& flow = settlement.approved.at(recipient);
        const auto kilograms = expected[recipient];
        const auto position =
            simultaneous ? interval::LocalCoordinate{1, 2} : interval::LocalCoordinate{recipient == 0 ? 1U : 4U, 5};
        require(flow.source == 1 && flow.recipient == 2 * recipient && flow.identity == 2 * recipient + 1 &&
                    interval::positionIdentity(flow.position).value().coordinate == position,
                "wrong transfer origin, recipient, identity or time");
        const auto mixture = world::pointComponents(fields, recipient);
        require(mixture.size() == 1 && mixture.front().component == 0, "recipient component");
        compare(mixture.front().kilograms, kilograms, "recipient kg");
        compare(fields.internalEnergyJoules.at(recipient), 10 * kilograms, "recipient internal J");
        const auto momentum = fields.momentumKilogramMetersPerSecond.at(recipient);
        require(momentum == world::Vector3Double{2 * kilograms, 0, 0}, "recipient momentum in kg m/s");
        totalJoules += fields.internalEnergyJoules.at(recipient) +
                       world::computeVectorLengthSquared(momentum) / (2 * mixture.front().kilograms);
    }
    compare(totalJoules, 7200, "internal plus kinetic J");
    compare(settlement.balance.after.totalEnergyJoules, totalJoules, "settlement J");
}

template <Case control, bool reversed> void check(OrderedBatches& queue) {
    const auto extents = contactVolumes();
    simulation::test::ControlPoints input;
    if constexpr (control == Case::symmetric) {
        for (std::size_t index = 0; index < extents.size(); ++index) {
            input.push_back({extents[index], {{0, 1}}, index == 1 ? 100.0 : 0.0, {}});
        }
    } else {
        input.push_back({extents[1], {{0, 600}}, 6000, {1200, 0, 0}});
    }
    world::MatterView matter;
    simulation::commitMatter(matter, input, simulation::test::controlLayout).value();
    execution::SampleStore<simulation::time::SampleTime, std::size_t> store{{matter, firstDay(), 0}};
    const auto before = store.read();
    const auto prepared = simulation::time::prepareDayTimeSample(before->time, 1).value();
    transfer::TransferSettlement settled;
    auto attempt = execution::beginSample<ContactGraph<control, reversed>>(
        store, before, prepared, ContactBindings{extents, settled}, {{1, "contacts", 1, interval::rootInterval(1)}});
    requireCommitted(execution::executeSample(attempt, queue));
    const auto after = store.read();
    const auto& fields = *after->matter->fields;
    require(after->time == prepared.after && after->continuation == 2 && fields.revision == 2,
            "expected one contact pass with two transfers");
    if constexpr (control == Case::symmetric) {
        require(fields.internalEnergyJoules == std::vector<double>{25, 50, 25},
                "contacts were not evaluated from the same 0 / 100 / 0 J state");
    } else {
        checkMass(fields, settled, control == Case::simultaneous);
    }
    for (std::size_t index = 0; index < fields.extents.size(); ++index) {
        const auto area = control == Case::symmetric ? index : 2 * index;
        require(fields.extents[index].cornersMeters == extents[area].cornersMeters, "wrong committed contact");
    }
}
} // namespace

void checkContacts() {
    for (const auto threads : {1U, 4U}) {
        WorkQueue workers{threads};
        for (const auto order : {CompletionOrder::forward, CompletionOrder::reverse, CompletionOrder::unrestricted}) {
            OrderedBatches queue{workers, order};
            check<Case::symmetric, false>(queue);
            check<Case::symmetric, true>(queue);
            check<Case::simultaneous, false>(queue);
            check<Case::simultaneous, true>(queue);
            check<Case::sequential, false>(queue);
            check<Case::sequential, true>(queue);
            require(queue.largestBatch >= 2, "contact branches did not run as an independent batch");
        }
    }
}
} // namespace derivean::engine::test::contacts
