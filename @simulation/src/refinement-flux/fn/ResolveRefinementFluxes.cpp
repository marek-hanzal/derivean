#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "interval/fn/Intervals.hpp"
#include "interval/schema/Interval.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "refinement-flux/fn/CombinePointFluxes.hpp"
#include "refinement-flux/fn/ProjectContactFlux.hpp"
#include "refinement-flux/fn/ReadContactFluxes.hpp"
#include "refinement-flux/fn/SettlePointFluxTimeline.hpp"
#include "refinement-flux/schema/ContactFluxTransfer.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include "refinement-flux/schema/PointFluxTimeline.hpp"
#include "refinement-flux/schema/RefinementEnergyExchange.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <map>
#include <set>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::simulation::transfer {
namespace {
using detail::PointFluxChange;
using detail::PointFluxTimeline;
using PointTimelines = std::map<std::uint32_t, PointFluxTimeline>;
using world::ExactMaterialFieldNumber;

PointFluxTimeline& pointTimeline(PointTimelines& timelines, const world::MaterialFields& fields, std::uint32_t point) {
    const auto entry = timelines.lower_bound(point);
    if (entry != timelines.end() && entry->first == point) {
        return entry->second;
    }
    return timelines
        .emplace_hint(entry, point, PointFluxTimeline{detail::refinementFluxBasis(fields.extents[point]), {}})
        ->second;
}

void addRate(PointFluxTimeline& timeline, const PointFluxChange& rate, const time::ExactSeconds& begin,
             const time::ExactSeconds& end) {
    detail::combinePointFluxes(timeline.rateBoundaries[begin], rate, 1);
    detail::combinePointFluxes(timeline.rateBoundaries[end], rate, -1);
}

void addContact(PointFluxTimeline& timeline, const detail::ContactFluxTransfer& transfer, double orientation) {
    const auto projection = detail::projectContactPosition(timeline.basis, transfer.positionMeters);
    const auto signedArea = world::rationalCoordinate(orientation * transfer.areaSquareMeters);
    PointFluxChange rate;
    for (const auto& component : transfer.components) {
        if (component.kilogramsPerSquareMeterSecond != 0) {
            detail::addAffineFlux(rate.components[component.component],
                                  signedArea * world::rationalCoordinate(component.kilogramsPerSquareMeterSecond),
                                  projection);
        }
    }
    const auto momentum =
        world::exactMaterialFieldPosition(transfer.momentumKilogramMetersPerSecondPerSquareMeterSecond);
    for (std::size_t axis = 0; axis < momentum.size(); ++axis) {
        detail::addAffineFlux(rate.momentum[axis], signedArea * momentum[axis], projection);
    }
    detail::addAffineFlux(rate.internalEnergy,
                          signedArea * world::rationalCoordinate(transfer.internalEnergyJoulesPerSquareMeterSecond),
                          projection);
    detail::addAffineFlux(rate.kineticEnergy,
                          signedArea * world::rationalCoordinate(transfer.kineticEnergyJoulesPerSquareMeterSecond), {});
    addRate(timeline, rate, transfer.beginSeconds, transfer.endSeconds);
}

bool transfersAnything(const detail::ContactFluxTransfer& transfer) {
    return transfer.internalEnergyJoulesPerSquareMeterSecond != 0 ||
           transfer.kineticEnergyJoulesPerSquareMeterSecond != 0 ||
           transfer.momentumKilogramMetersPerSecondPerSquareMeterSecond != world::Vector3Double{} ||
           std::ranges::any_of(transfer.components, [](const auto& component) {
               return component.kilogramsPerSquareMeterSecond != 0;
           });
}

std::expected<void, std::string> addEnergyExchanges(PointTimelines& timelines, const world::MaterialFields& fields,
                                                    std::span<const RefinementEnergyExchange> exchanges,
                                                    const time::PhysicalInterval& active) {
    std::set<std::uint32_t> exchanged;
    for (const auto& exchange : exchanges) {
        if (exchange.point >= fields.extents.size() || !std::isfinite(exchange.internalToKineticJoules) ||
            !exchanged.insert(exchange.point).second) {
            return std::unexpected("invalid or duplicate local refinement energy exchange");
        }
        if (exchange.internalToKineticJoules != 0) {
            auto& timeline = pointTimeline(timelines, fields, exchange.point);
            const ExactMaterialFieldNumber energyRate = world::rationalCoordinate(exchange.internalToKineticJoules) /
                                                        ExactMaterialFieldNumber{active.durationSeconds};
            PointFluxChange rate;
            detail::addAffineFlux(rate.internalEnergy, -energyRate, {});
            detail::addAffineFlux(rate.kineticEnergy, energyRate, {});
            addRate(timeline, rate, active.beginSeconds, active.beginSeconds + active.durationSeconds);
        }
    }
    return {};
}
} // namespace

std::expected<std::vector<RefinementFluxPoint>, std::string> resolveRefinementFluxes(
    const world::MatterView& base, const interval::Interval& root, const time::PhysicalInterval& sample,
    std::span<const RefinementFlux> fluxes, std::span<const RefinementEnergyExchange> energyExchanges,
    const interval::Interval& settlementInterval) {
    const auto rootBounds = interval::intervalBounds(root);
    const auto activeBounds = interval::intervalBounds(settlementInterval ? settlementInterval : root);
    if (!base || !base->fields || !rootBounds || rootBounds->parent || !activeBounds ||
        activeBounds->rootIdentity != rootBounds->rootIdentity) {
        return std::unexpected(
            "refinement flux requires a matter view and a settlement interval under its sample root");
    }
    const auto active = time::physicalInterval(sample, settlementInterval ? settlementInterval : root);
    if (!active) {
        return std::unexpected("invalid physical settlement interval for refinement flux");
    }
    const auto transfers = detail::readContactFluxes(base, rootBounds->rootIdentity, sample, *active, fluxes);
    if (!transfers) {
        return std::unexpected(transfers.error());
    }
    PointTimelines timelines;
    std::vector<const detail::ContactFluxTransfer*> zeroRates;
    for (const auto& transfer : *transfers) {
        if (!transfersAnything(transfer)) {
            zeroRates.push_back(&transfer);
            continue;
        }
        addContact(pointTimeline(timelines, *base->fields, transfer.firstPoint), transfer, -1);
        addContact(pointTimeline(timelines, *base->fields, transfer.secondPoint), transfer, 1);
    }
    if (auto added = addEnergyExchanges(timelines, *base->fields, energyExchanges, *active); !added) {
        return std::unexpected(std::move(added.error()));
    }
    // A positive-area declaration still contributes its time boundaries at zero rate.
    // Only owners with a nonzero transfer or conversion have a timeline to check.
    for (const auto* transfer : zeroRates) {
        for (const auto point : {transfer->firstPoint, transfer->secondPoint}) {
            if (const auto timeline = timelines.find(point); timeline != timelines.end()) {
                timeline->second.rateBoundaries.try_emplace(transfer->beginSeconds);
                timeline->second.rateBoundaries.try_emplace(transfer->endSeconds);
            }
        }
    }
    std::vector<RefinementFluxPoint> replacements;
    replacements.reserve(timelines.size());
    for (const auto& [point, timeline] : timelines) {
        auto result = detail::settlePointFluxTimeline(*base->fields, point, timeline);
        if (!result) {
            return std::unexpected("refinement flux at point " + std::to_string(point) + ": " + result.error());
        }
        replacements.push_back({point, std::move(*result)});
    }
    return replacements;
}
} // namespace derivean::simulation::transfer
