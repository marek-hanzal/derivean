#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/schema/CarrierReference.hpp"
#include "history/schema/HistoryPosition.hpp"

#include <cstdint>

namespace derivean::simulation::history {

enum class HistoryDomainKind : std::uint16_t {
    Unspecified = 0U,
    PlanetaryRun = 1U,
    CrustalSurface = 2U,
    CrustalImpacts = 3U,
    SurfaceFlow = 4U,
    SurfaceBolides = 5U,
    SeismicMechanics = 6U,
};

enum class HistoryEventKind : std::uint16_t {
    Unspecified = 0U,
    BolideEntry = 1U,
    CraterFormation = 2U,
    EarthquakeRupture = 3U,
    RockfallTrigger = 4U,
    SurfaceFlowSplash = 5U,
    SubductionTransfer = 6U,
    ArcEmplacement = 7U,
    Delamination = 8U,
    ThermalAblation = 9U,
    ChannelFlowTransfer = 10U,
    CohortInjection = 11U,
    IntervalCommit = 12U,
    EjectaDeposition = 13U,
    FissureFormation = 14U,
    TalusDeposition = 15U,
    ClockModeTransition = 16U,
};

struct HistoryEventRecord {
    std::uint64_t eventIdentifier = invalidHistoryEventIdentifier;
    std::uint64_t causeEventIdentifier = invalidHistoryEventIdentifier;
    HistoryDomainKind domainKind = HistoryDomainKind::Unspecified;
    HistoryEventKind eventKind = HistoryEventKind::Unspecified;
    HistoryPosition position{};
    CarrierReference carrier{};
    double primaryQuantity = 0.0;
    double secondaryQuantity = 0.0;
    std::uint64_t payloadChannelIndex = 0U;

    bool operator==(const HistoryEventRecord&) const = default;
};

} // namespace derivean::simulation::history
