#include "refinement-flux/fn/ReadContactFluxes.hpp"
#include "interval/fn/Intervals.hpp"
#include "interval/schema/Interval.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter-contact/schema/MatterContactReading.hpp"
#include "refinement-flux/schema/ComponentFluxDensity.hpp"
#include "refinement-flux/schema/ContactFluxTransfer.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <iterator>
#include <map>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::simulation::transfer::detail {
namespace {
bool finiteRates(const RefinementFlux& flux) {
    return std::isfinite(flux.internalEnergyJoulesPerSquareMeterSecond) &&
           std::isfinite(flux.kineticEnergyJoulesPerSquareMeterSecond) &&
           world::finitePosition(flux.momentumKilogramMetersPerSecondPerSquareMeterSecond) &&
           std::ranges::all_of(flux.components, [](const auto& component) {
               return std::isfinite(component.kilogramsPerSquareMeterSecond);
           });
}
} // namespace

std::expected<std::vector<ContactFluxTransfer>, std::string> readContactFluxes(const world::MatterView& base,
                                                                               const interval::Interval& root,
                                                                               const time::PhysicalInterval& sample,
                                                                               std::span<const RefinementFlux> fluxes) {
    const auto rootBounds = interval::intervalBounds(root);
    if (!base || !base->fields || !rootBounds || rootBounds->parent || sample.durationSeconds <= 0 ||
        sample.beginSeconds < 0) {
        return std::unexpected("refinement flux requires a matter view and a positive, complete sample root");
    }
    std::vector<ContactFluxTransfer> transfers;
    std::map<std::uint32_t, world::MatterContactReading> contacts;
    for (const auto& flux : fluxes) {
        if (flux.firstPoint == flux.secondPoint || flux.firstPoint >= base->fields->extents.size() ||
            flux.secondPoint >= base->fields->extents.size() || !finiteRates(flux)) {
            return std::unexpected("invalid refinement flux endpoints or density");
        }
        const auto firstBounds = interval::intervalBounds(flux.firstInterval);
        const auto secondBounds = interval::intervalBounds(flux.secondInterval);
        if (!firstBounds || !secondBounds || firstBounds->rootIdentity != rootBounds->rootIdentity ||
            secondBounds->rootIdentity != rootBounds->rootIdentity) {
            return std::unexpected("refinement flux intervals must belong to the sample root");
        }
        const auto firstTime = time::physicalInterval(sample, flux.firstInterval);
        const auto secondTime = time::physicalInterval(sample, flux.secondInterval);
        if (!firstTime || !secondTime) {
            return std::unexpected("invalid physical interval for refinement flux");
        }
        const auto begin = std::max(firstTime->beginSeconds, secondTime->beginSeconds);
        const auto end = std::min(firstTime->beginSeconds + firstTime->durationSeconds,
                                  secondTime->beginSeconds + secondTime->durationSeconds);
        auto components = flux.components;
        std::ranges::sort(components, {}, &ComponentFluxDensity::component);
        if (std::ranges::adjacent_find(components, {}, &ComponentFluxDensity::component) != components.end()) {
            return std::unexpected("duplicate component in refinement flux");
        }
        if (begin >= end) {
            continue;
        }
        const auto [first, second] = std::minmax(flux.firstPoint, flux.secondPoint);
        auto contact = contacts.find(first);
        if (contact == contacts.end()) {
            auto reading = world::readMatterContactsWithExactCentroids(
                base, first, world::volumeBounds(base->fields->extents[first]));
            if (!reading) {
                return std::unexpected(std::move(reading.error()));
            }
            contact = contacts.emplace(first, std::move(*reading)).first;
        }
        const auto& patches = contact->second.patches;
        const auto patch = std::ranges::find(patches, second, &world::MatterContactPatch::oppositePoint);
        if (patch == patches.end()) {
            continue;
        }
        const double orientation = first == flux.firstPoint ? 1 : -1;
        for (auto& component : components) {
            component.kilogramsPerSquareMeterSecond *= orientation;
        }
        transfers.push_back(
            {first, second, begin, end, patch->areaSquareMeters,
             contact->second.exactCentroidsMeters[static_cast<std::size_t>(std::distance(patches.begin(), patch))],
             std::move(components), orientation * flux.internalEnergyJoulesPerSquareMeterSecond,
             orientation * flux.kineticEnergyJoulesPerSquareMeterSecond,
             world::scaleVector(flux.momentumKilogramMetersPerSecondPerSquareMeterSecond, orientation)});
    }
    const auto transferOrder = [](const ContactFluxTransfer& transfer) {
        return std::tie(transfer.firstPoint, transfer.secondPoint, transfer.beginSeconds, transfer.endSeconds);
    };
    std::ranges::sort(transfers, {}, transferOrder);
    for (std::size_t index = 1; index < transfers.size(); ++index) {
        const auto& previous = transfers[index - 1];
        const auto& current = transfers[index];
        if (previous.firstPoint == current.firstPoint && previous.secondPoint == current.secondPoint &&
            previous.endSeconds > current.beginSeconds) {
            return std::unexpected("overlapping refinement flux proposals on one contact");
        }
    }
    return transfers;
}
} // namespace derivean::simulation::transfer::detail
