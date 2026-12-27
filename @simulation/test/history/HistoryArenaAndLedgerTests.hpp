// Cohesive paged history channel and causal ledger test helpers (330 lines):
// checks pointer stability, O(1) rollback, runaway caps, ASan poisoning, binary seek, consumer cursors,
// FORWARD_REF rejection, and causal DAG queries.
#pragma once

#include "SimulationTestSupport.hpp"
#include "history/constant/HistoryConstants.hpp"
#include "history/fn/AddressSanitizerPoisoning.hpp"
#include "history/schema/HistoryConsumerCursor.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "history/service/PagedHistoryChannel.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::test {

inline void checkPagedHistoryChannelAndCausalLedger(int& failures) {
    using namespace derivean::simulation::history;

    struct SampleChannelRecord {
        std::uint64_t sequenceNumber = 0U;
        double quantity = 0.0;
        bool operator==(const SampleChannelRecord&) const = default;
    };

    PagedHistoryChannel<SampleChannelRecord> channel;
    constexpr std::size_t recordCount = 10'500U;
    const SampleChannelRecord* firstRecordAddress = nullptr;
    const SampleChannelRecord* boundaryRecordAddress = nullptr;
    bool allAppendsSucceeded = true;

    for (std::size_t index = 0U; index < recordCount; ++index) {
        const auto appended = channel.append(SampleChannelRecord{
            .sequenceNumber = static_cast<std::uint64_t>(index * 3U + 10U),
            .quantity = static_cast<double>(index) * 0.5,
        });
        if (!appended || *appended != index) {
            allAppendsSucceeded = false;
            break;
        }
        if (index == 0U) {
            firstRecordAddress = &channel[0U];
        } else if (index == defaultPagedHistoryChannelRecordsPerPage - 1U) {
            boundaryRecordAddress = &channel[index];
        }
    }

    requireSimulationCondition(
        failures,
        allAppendsSucceeded && channel.size() == recordCount && channel.publishedCount() == recordCount &&
            channel.pageCount() == 3U && &channel[0U] == firstRecordAddress &&
            &channel[defaultPagedHistoryChannelRecordsPerPage - 1U] == boundaryRecordAddress &&
            firstRecordAddress->sequenceNumber == 10U &&
            boundaryRecordAddress->sequenceNumber ==
                static_cast<std::uint64_t>((defaultPagedHistoryChannelRecordsPerPage - 1U) * 3U + 10U),
        "PagedHistoryChannel stores > 10,000 records across pages with exact pointer stability");

    // O(log pages) binary seek at page boundaries and out-of-range targets.
    const auto keyProjection = [](const SampleChannelRecord& record) noexcept {
        return record.sequenceNumber;
    };
    const std::size_t seekFirst = channel.lowerBoundByKey(std::uint64_t{10U}, keyProjection);
    const std::size_t seekPageBoundary = channel.lowerBoundByKey(
        static_cast<std::uint64_t>(defaultPagedHistoryChannelRecordsPerPage * 3U + 10U), keyProjection);
    const std::size_t seekBetween = channel.lowerBoundByKey(std::uint64_t{12U}, keyProjection);
    const std::size_t seekPastEnd = channel.lowerBoundByKey(std::uint64_t{999'999U}, keyProjection);
    requireSimulationCondition(failures,
                               seekFirst == 0U && seekPageBoundary == defaultPagedHistoryChannelRecordsPerPage &&
                                   seekBetween == 1U && seekPastEnd == recordCount,
                               "PagedHistoryChannel lowerBoundByKey finds exact indices across page boundaries");

    // Candidate rollback, ASan poisoning of rolled-back slots, consumer cursor, and technical safety cap.
    HistoryConsumerCursor cursor{.consumerIdentifier = 7U};
    std::size_t consumedTotal = 0U;
    consumedTotal += channel.consumePublished(cursor, [](std::size_t, const SampleChannelRecord&) noexcept {
    });
    requireSimulationCondition(failures, consumedTotal == recordCount && cursor.nextRecordIndex == recordCount,
                               "HistoryConsumerCursor consumes published records cleanly");

    channel.beginCandidate();
    const auto candidateIndex = channel.append(SampleChannelRecord{.sequenceNumber = 1'000'000U, .quantity = -1.0});
    const SampleChannelRecord* rolledBackSlotPointer = candidateIndex ? &channel[*candidateIndex] : nullptr;
    const std::size_t consumedDuringCandidate =
        channel.consumePublished(cursor, [](std::size_t, const SampleChannelRecord&) noexcept {
        });
    requireSimulationCondition(failures,
                               candidateIndex.has_value() && channel.size() == recordCount + 1U &&
                                   channel.publishedCount() == recordCount && consumedDuringCandidate == 0U,
                               "Uncommitted candidate records stay invisible to publishedCount and consumer cursors");

    channel.rollbackCandidate();
    requireSimulationCondition(failures, channel.size() == recordCount && channel.publishedCount() == recordCount,
                               "PagedHistoryChannel rollbackCandidate restores published count in O(1)");
    if (isAddressSanitizerActive() && rolledBackSlotPointer != nullptr) {
        requireSimulationCondition(failures, isMemoryAddressPoisoned(rolledBackSlotPointer),
                                   "ASan poisons PagedHistoryChannel rolled-back record slot");
    }

    PagedHistoryChannel<SampleChannelRecord, 64U> boundedChannel(100U);
    for (std::size_t index = 0U; index < 100U; ++index) {
        static_cast<void>(boundedChannel.append(SampleChannelRecord{.sequenceNumber = index, .quantity = 1.0}));
    }
    const auto capExceeded = boundedChannel.append(SampleChannelRecord{.sequenceNumber = 100U, .quantity = 1.0});
    requireSimulationCondition(failures, !capExceeded.has_value() && boundedChannel.size() == 100U,
                               "PagedHistoryChannel technical safety cap rejects overflow without corrupting records");

    // H08 FORWARD_REF rejection: forward, self, missing, and cross-run causeEventIdentifier must be rejected without
    // advancing nextEventIdentifier() or inserting orphan events.
    CausalHistoryLedger forwardReferenceLedger;
    const auto selfReferenceResult = forwardReferenceLedger.recordEvent(HistoryEventRecord{
        .causeEventIdentifier = 1U,
        .domainKind = HistoryDomainKind::CrustalImpacts,
        .eventKind = HistoryEventKind::CraterFormation,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 1U},
    });
    const auto futureReferenceResult = forwardReferenceLedger.recordEvent(HistoryEventRecord{
        .causeEventIdentifier = 2U,
        .domainKind = HistoryDomainKind::CrustalImpacts,
        .eventKind = HistoryEventKind::CraterFormation,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 1U},
    });
    const auto missingReferenceResult = forwardReferenceLedger.recordEvent(HistoryEventRecord{
        .causeEventIdentifier = 999U,
        .domainKind = HistoryDomainKind::CrustalImpacts,
        .eventKind = HistoryEventKind::CraterFormation,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 1U},
    });
    const auto validRootEvent = forwardReferenceLedger.recordEvent(HistoryEventRecord{
        .domainKind = HistoryDomainKind::SurfaceBolides,
        .eventKind = HistoryEventKind::BolideEntry,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 1U},
    });
    const auto crossRunReferenceResult = forwardReferenceLedger.recordEvent(HistoryEventRecord{
        .causeEventIdentifier = validRootEvent.value_or(invalidHistoryEventIdentifier),
        .domainKind = HistoryDomainKind::CrustalImpacts,
        .eventKind = HistoryEventKind::CraterFormation,
        .position = HistoryPosition{.runIdentifier = 2U, .publishSequence = 1U},
    });
    requireSimulationCondition(
        failures,
        !selfReferenceResult.has_value() && !futureReferenceResult.has_value() && !missingReferenceResult.has_value() &&
            validRootEvent.has_value() && *validRootEvent == 1U && !crossRunReferenceResult.has_value() &&
            forwardReferenceLedger.totalEventCount() == 1U && forwardReferenceLedger.nextEventIdentifier() == 2U,
        "H08 FORWARD_REF: CausalHistoryLedger rejects self, future, missing, and cross-run causeEventIdentifier "
        "without advancing nextEventIdentifier");

    // CausalHistoryLedger: bolide -> crater and earthquake -> rockfall -> splash DAGs + zero ghost events on rollback.
    CausalHistoryLedger ledger;
    const auto bolideIdentifier = ledger.recordEvent(HistoryEventRecord{
        .domainKind = HistoryDomainKind::SurfaceBolides,
        .eventKind = HistoryEventKind::BolideEntry,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 1U, .substepIndex = 1U},
        .carrier = CarrierReference{.carrierKind = CarrierKind::BolideBody, .localIndex = 5U},
        .primaryQuantity = 1.0e12,
    });
    const auto craterIdentifier = ledger.recordEvent(HistoryEventRecord{
        .causeEventIdentifier = bolideIdentifier.value_or(invalidHistoryEventIdentifier),
        .domainKind = HistoryDomainKind::CrustalImpacts,
        .eventKind = HistoryEventKind::CraterFormation,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 1U, .substepIndex = 1U},
        .carrier = CarrierReference{.carrierKind = CarrierKind::PlanetaryCell, .localIndex = 42U},
        .primaryQuantity = 25'000.0,
    });
    const auto earthquakeIdentifier = ledger.recordEvent(HistoryEventRecord{
        .domainKind = HistoryDomainKind::SeismicMechanics,
        .eventKind = HistoryEventKind::EarthquakeRupture,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 2U, .substepIndex = 4U},
        .carrier = CarrierReference{.carrierKind = CarrierKind::FaultSegment, .localIndex = 9U},
        .primaryQuantity = 7.4,
    });
    const auto rockfallIdentifier = ledger.recordEvent(HistoryEventRecord{
        .causeEventIdentifier = earthquakeIdentifier.value_or(invalidHistoryEventIdentifier),
        .domainKind = HistoryDomainKind::SeismicMechanics,
        .eventKind = HistoryEventKind::RockfallTrigger,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 2U, .substepIndex = 5U},
        .carrier = CarrierReference{.carrierKind = CarrierKind::SurfaceTile, .localIndex = 12U},
        .primaryQuantity = 4.0e8,
    });
    const auto splashIdentifier = ledger.recordEvent(HistoryEventRecord{
        .causeEventIdentifier = rockfallIdentifier.value_or(invalidHistoryEventIdentifier),
        .domainKind = HistoryDomainKind::SurfaceFlow,
        .eventKind = HistoryEventKind::SurfaceFlowSplash,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 2U, .substepIndex = 6U},
        .carrier = CarrierReference{.carrierKind = CarrierKind::SurfaceTile, .localIndex = 12U},
        .primaryQuantity = 8.5,
    });

    const auto craterAncestors = ledger.collectCausalAncestors(craterIdentifier.value_or(0U));
    const auto splashAncestors = ledger.collectCausalAncestors(splashIdentifier.value_or(0U));
    const auto earthquakeDescendants = ledger.collectCausalDescendants(earthquakeIdentifier.value_or(0U));
    requireSimulationCondition(
        failures,
        bolideIdentifier && craterIdentifier && earthquakeIdentifier && rockfallIdentifier && splashIdentifier &&
            craterAncestors.size() == 1U && craterAncestors[0].eventIdentifier == *bolideIdentifier &&
            splashAncestors.size() == 2U && splashAncestors[0].eventIdentifier == *rockfallIdentifier &&
            splashAncestors[1].eventIdentifier == *earthquakeIdentifier && earthquakeDescendants.size() == 2U &&
            earthquakeDescendants[0].eventIdentifier == *rockfallIdentifier &&
            earthquakeDescendants[1].eventIdentifier == *splashIdentifier,
        "CausalHistoryLedger resolves bolide->crater and earthquake->rockfall->splash causal DAGs");

    const std::uint64_t nextIdentifierBeforeCandidate = ledger.nextEventIdentifier();
    ledger.beginCandidate();
    const auto ghostIdentifier = ledger.recordEvent(HistoryEventRecord{
        .causeEventIdentifier = *earthquakeIdentifier,
        .domainKind = HistoryDomainKind::SurfaceFlow,
        .eventKind = HistoryEventKind::SurfaceFlowSplash,
        .position = HistoryPosition{.runIdentifier = 1U, .publishSequence = 3U, .substepIndex = 9U},
    });
    requireSimulationCondition(
        failures, ghostIdentifier.has_value() && ledger.totalEventCount() == 6U && ledger.publishedEventCount() == 5U,
        "CausalHistoryLedger isolates uncommitted candidate events from published count");
    ledger.rollbackCandidate();
    requireSimulationCondition(
        failures,
        ledger.totalEventCount() == 5U && ledger.publishedEventCount() == 5U &&
            ledger.nextEventIdentifier() == nextIdentifierBeforeCandidate &&
            ledger.findEventByIdentifier(*ghostIdentifier) == nullptr &&
            ledger.collectCausalDescendants(*earthquakeIdentifier).size() == 2U,
        "CausalHistoryLedger rollback leaves zero ghost events and restores identifier sequence");

    // H05/H09: Sub-second ExactSeconds precision + recordEventBatch topological ordering, cycle rejection, atomic
    // rollback on mandatory failure, and measurable skip count on optional failure.
    const time::ExactSeconds earlySubSecond = makeExactSecondsFromDoubleSeconds(12.125);
    const time::ExactSeconds lateSubSecond = makeExactSecondsFromDoubleSeconds(12.625);
    requireSimulationCondition(failures,
                               earlySubSecond == time::ExactSeconds::fromNormalized(12, 1U, 8U) &&
                                   lateSubSecond == time::ExactSeconds::fromNormalized(12, 5U, 8U) &&
                                   earlySubSecond < lateSubSecond &&
                                   (lateSubSecond - earlySubSecond) == time::ExactSeconds{1U, 2U},
                               "H09 makeExactSecondsFromDoubleSeconds preserves sub-second spacing within one second");

    CausalHistoryLedger batchLedger;
    CausalEventBatch orderedBatch{};
    // Place child at index 0 and parent at index 1 to verify deterministic topological sorting.
    orderedBatch.entries.push_back(LocalCausalEventEntry{
        .record =
            HistoryEventRecord{
                .domainKind = HistoryDomainKind::SurfaceBolides,
                .eventKind = HistoryEventKind::CraterFormation,
                .position =
                    HistoryPosition{
                        .runIdentifier = 9U,
                        .exactTimeSeconds = earlySubSecond,
                        .phaseIdentifier = 2U,
                    },
                .carrier = CarrierReference{.carrierKind = CarrierKind::SurfaceTile,
                                            .surfaceTileFaceIndex = 2U,
                                            .surfaceTileHorizontalIndex = 4,
                                            .surfaceTileVerticalIndex = -3},
            },
        .localCauseIndex = 1U,
        .stableLocalKey = 20U,
        .mandatory = true,
    });
    orderedBatch.entries.push_back(LocalCausalEventEntry{
        .record =
            HistoryEventRecord{
                .domainKind = HistoryDomainKind::SurfaceBolides,
                .eventKind = HistoryEventKind::BolideEntry,
                .position =
                    HistoryPosition{
                        .runIdentifier = 9U,
                        .exactTimeSeconds = earlySubSecond,
                        .phaseIdentifier = 1U,
                    },
                .carrier = CarrierReference{.carrierKind = CarrierKind::BolideBody,
                                            .surfaceTileFaceIndex = 2U,
                                            .surfaceTileHorizontalIndex = 4,
                                            .surfaceTileVerticalIndex = -3},
            },
        .localCauseIndex = noLocalCauseEventIndex,
        .stableLocalKey = 10U,
        .mandatory = true,
    });
    const auto batchCommitted = batchLedger.recordEventBatch(orderedBatch, 9U, 1U);
    const auto tileQuery =
        batchLedger.collectPublishedEventsForSurfaceTile(2U, 4, -3, batchLedger.publishedEventCount());
    requireSimulationCondition(
        failures,
        batchCommitted.has_value() && batchCommitted->assignedEventIdentifiers.size() == 2U &&
            batchCommitted->assignedEventIdentifiers[1U] < batchCommitted->assignedEventIdentifiers[0U] &&
            batchLedger.findEventByIdentifier(batchCommitted->assignedEventIdentifiers[0U])->causeEventIdentifier ==
                batchCommitted->assignedEventIdentifiers[1U] &&
            tileQuery.size() == 2U,
        "H05/H09 recordEventBatch sorts local dependencies topologically and indexes concrete SurfaceTile keys");

    // 2-node local cycle must be rejected with zero inserted records.
    CausalEventBatch cyclicBatch{};
    cyclicBatch.entries.push_back(LocalCausalEventEntry{
        .record = HistoryEventRecord{.domainKind = HistoryDomainKind::SeismicMechanics,
                                     .eventKind = HistoryEventKind::EarthquakeRupture,
                                     .position = HistoryPosition{.runIdentifier = 9U}},
        .localCauseIndex = 1U,
    });
    cyclicBatch.entries.push_back(LocalCausalEventEntry{
        .record = HistoryEventRecord{.domainKind = HistoryDomainKind::SeismicMechanics,
                                     .eventKind = HistoryEventKind::FissureFormation,
                                     .position = HistoryPosition{.runIdentifier = 9U}},
        .localCauseIndex = 0U,
    });
    const std::size_t countBeforeCycle = batchLedger.totalEventCount();
    const bool cycleRejected = !batchLedger.recordEventBatch(cyclicBatch, 9U, 2U).has_value() &&
                               batchLedger.totalEventCount() == countBeforeCycle;
    requireSimulationCondition(failures, cycleRejected,
                               "H08/H05 recordEventBatch rejects causal cycles without inserting partial events");

    // Bounded capacity = 1: mandatory second entry rolls back entire batch; optional second entry records measurable
    // skip.
    CausalHistoryLedger mandatoryCapLedger(1U);
    const auto mandatoryOverflow = mandatoryCapLedger.recordEventBatch(orderedBatch, 9U, 1U);
    requireSimulationCondition(failures,
                               !mandatoryOverflow.has_value() && mandatoryCapLedger.totalEventCount() == 0U &&
                                   mandatoryCapLedger.nextEventIdentifier() == 1U,
                               "H09 mandatory write failure in recordEventBatch cancels whole batch with zero orphans");

    CausalHistoryLedger optionalCapLedger(1U);
    CausalEventBatch optionalChildBatch = orderedBatch;
    optionalChildBatch.entries[0U].mandatory = false;
    const auto optionalOverflow = optionalCapLedger.recordEventBatch(optionalChildBatch, 9U, 1U);
    requireSimulationCondition(
        failures,
        optionalOverflow.has_value() && optionalOverflow->skippedOptionalEventCount == 1U &&
            optionalCapLedger.totalEventCount() == 1U && optionalOverflow->assignedEventIdentifiers[1U] == 1U &&
            optionalOverflow->assignedEventIdentifiers[0U] == invalidHistoryEventIdentifier,
        "H09 optional telemetry failure commits mandatory parent and exposes measurable skip count");
}

} // namespace derivean::simulation::test
