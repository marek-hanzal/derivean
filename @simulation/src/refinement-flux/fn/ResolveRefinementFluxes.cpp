#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "interval/schema/Interval.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "refinement-flux/fn/ApplyPointFlux.hpp"
#include "refinement-flux/fn/ProjectComponentFlux.hpp"
#include "refinement-flux/fn/ProjectContactFlux.hpp"
#include "refinement-flux/fn/ReadContactFluxes.hpp"
#include "refinement-flux/schema/ContactFluxTransfer.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include "refinement-flux/schema/RefinementEnergyExchange.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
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
using PointChanges = std::map<std::uint32_t, PointFluxChange>;
using world::ExactMaterialFieldNumber;

PointFluxChange& pointChange(PointChanges& changes, const world::MaterialFields& fields, std::uint32_t point) {
    const auto entry = changes.lower_bound(point);
    if (entry != changes.end() && entry->first == point) {
        return entry->second;
    }
    return changes
        .emplace_hint(entry, point, PointFluxChange{detail::refinementFluxBasis(fields.extents[point]), {}, {}, {}, {}})
        ->second;
}

void addContact(PointFluxChange& change, const detail::ContactFluxTransfer& transfer, double orientation) {
    const auto projection = detail::projectContactPosition(change.basis, transfer.positionMeters);
    const auto signedArea = world::rationalCoordinate(orientation * transfer.areaSquareMeters);
    const ExactMaterialFieldNumber measure =
        signedArea * ExactMaterialFieldNumber{transfer.endSeconds - transfer.beginSeconds};
    for (const auto& component : transfer.components) {
        if (component.kilogramsPerSquareMeterSecond != 0) {
            detail::addComponentFlux(change.components[component.component], change.basis, projection,
                                     signedArea * world::rationalCoordinate(component.kilogramsPerSquareMeterSecond),
                                     transfer.beginSeconds, transfer.endSeconds);
        }
    }
    const auto momentum =
        world::exactMaterialFieldPosition(transfer.momentumKilogramMetersPerSecondPerSquareMeterSecond);
    for (std::size_t axis = 0; axis < momentum.size(); ++axis) {
        detail::addAffineFlux(change.momentum[axis], measure * momentum[axis], projection);
    }
    detail::addAffineFlux(change.internalEnergy,
                          measure * world::rationalCoordinate(transfer.internalEnergyJoulesPerSquareMeterSecond),
                          projection);
    detail::addAffineFlux(change.kineticEnergy,
                          measure * world::rationalCoordinate(transfer.kineticEnergyJoulesPerSquareMeterSecond), {});
}

bool transfersAnything(const detail::ContactFluxTransfer& transfer) {
    return transfer.internalEnergyJoulesPerSquareMeterSecond != 0 ||
           transfer.kineticEnergyJoulesPerSquareMeterSecond != 0 ||
           transfer.momentumKilogramMetersPerSecondPerSquareMeterSecond != world::Vector3Double{} ||
           std::ranges::any_of(transfer.components, [](const auto& component) {
               return component.kilogramsPerSquareMeterSecond != 0;
           });
}
} // namespace

std::expected<std::vector<RefinementFluxPoint>, std::string> resolveRefinementFluxes(
    const world::MatterView& base, const interval::Interval& root, const time::PhysicalInterval& sample,
    std::span<const RefinementFlux> fluxes, std::span<const RefinementEnergyExchange> energyExchanges,
    const interval::Interval&) {
    const auto transfers = detail::readContactFluxes(base, root, sample, fluxes);
    if (!transfers) {
        return std::unexpected(transfers.error());
    }
    PointChanges changes;
    for (const auto& transfer : *transfers) {
        if (transfersAnything(transfer)) {
            addContact(pointChange(changes, *base->fields, transfer.firstPoint), transfer, -1);
            addContact(pointChange(changes, *base->fields, transfer.secondPoint), transfer, 1);
        }
    }

    std::set<std::uint32_t> exchanged;
    for (const auto& exchange : energyExchanges) {
        if (exchange.point >= base->fields->extents.size() || !std::isfinite(exchange.internalToKineticJoules) ||
            !exchanged.insert(exchange.point).second) {
            return std::unexpected("invalid or duplicate local refinement energy exchange");
        }
        if (exchange.internalToKineticJoules != 0) {
            auto& change = pointChange(changes, *base->fields, exchange.point);
            const auto energy = world::rationalCoordinate(exchange.internalToKineticJoules);
            detail::addAffineFlux(change.internalEnergy, -energy, {});
            detail::addAffineFlux(change.kineticEnergy, energy, {});
        }
    }

    std::vector<RefinementFluxPoint> replacements;
    replacements.reserve(changes.size());
    for (const auto& [point, change] : changes) {
        auto result = detail::applyPointFlux(*base->fields, point, change);
        if (!result) {
            return std::unexpected("refinement flux at point " + std::to_string(point) + ": " + result.error());
        }
        replacements.push_back({point, std::move(*result)});
    }
    return replacements;
}
} // namespace derivean::simulation::transfer
