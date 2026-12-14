#include "refinement-flux/fn/ReadContactFluxes.hpp"
#include "interaction-transfer/fn/ContactFootprint.hpp"
#include "interaction-transfer/fn/PartitionContactFluxes.hpp"
#include "interaction-transfer/schema/SelectedContactFlux.hpp"
#include "interval/fn/Intervals.hpp"
#include "interval/schema/Interval.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter-contact/schema/MatterContactReading.hpp"
#include "refinement-flux/schema/ComponentFluxDensity.hpp"
#include "refinement-flux/schema/ContactFluxTransfer.hpp"
#include "refinement-flux/schema/RefinementFlux.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-dependency/fn/ClosedSpatialRegion.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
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

double orientedRate(double rate, double orientation) {
    return rate == 0 ? 0.0 : orientation * rate;
}

auto contactReadKey(std::uint32_t point, const world::SpaceBox& region) {
    const auto& lower = region.lowerMeters;
    const auto& upper = region.upperMeters;
    return std::tuple{point,
                      lower.coordinateX,
                      lower.coordinateY,
                      lower.coordinateZ,
                      upper.coordinateX,
                      upper.coordinateY,
                      upper.coordinateZ};
}

using ContactReadings = std::map<decltype(contactReadKey(0, {})), world::MatterContactReading>;

std::expected<const world::MatterContactReading*, std::string> contactReading(ContactReadings& readings,
                                                                              const world::MatterView& source,
                                                                              std::uint32_t owner,
                                                                              const world::SpaceBox& region) {
    const auto key = contactReadKey(owner, region);
    auto entry = readings.lower_bound(key);
    if (entry == readings.end() || entry->first != key) {
        auto reading = world::readMatterContactsWithExactCentroids(source, owner, region);
        if (!reading) {
            return std::unexpected(std::move(reading.error()));
        }
        entry = readings.emplace_hint(entry, key, std::move(*reading));
    }
    return &entry->second;
}
} // namespace

std::expected<std::vector<ContactFluxTransfer>, std::string> readContactFluxes(const world::MatterView& base,
                                                                               std::uint64_t rootIdentity,
                                                                               const time::PhysicalInterval& sample,
                                                                               const time::PhysicalInterval& active,
                                                                               std::span<const RefinementFlux> fluxes) {
    const auto activeEnd = active.beginSeconds + active.durationSeconds;
    std::vector<SelectedContactFlux> selected;
    ContactReadings readings;
    for (const auto& flux : fluxes) {
        if (flux.firstPoint == flux.secondPoint || flux.firstPoint >= base->fields->extents.size() ||
            flux.secondPoint >= base->fields->extents.size() || !finiteRates(flux)) {
            return std::unexpected("invalid refinement flux endpoints or density");
        }
        if (flux.contact &&
            (flux.contact->source != base || !refinement::validClosedSpatialRegion(flux.contact->region))) {
            return std::unexpected(
                "refinement flux contact requires the current matter view and a finite ordered crop");
        }
        const auto firstBounds = interval::intervalBounds(flux.firstInterval);
        const auto secondBounds = interval::intervalBounds(flux.secondInterval);
        if (!firstBounds || !secondBounds || firstBounds->rootIdentity != rootIdentity ||
            secondBounds->rootIdentity != rootIdentity) {
            return std::unexpected("refinement flux intervals must belong to the sample root");
        }
        const auto firstTime = time::physicalInterval(sample, flux.firstInterval);
        const auto secondTime = time::physicalInterval(sample, flux.secondInterval);
        if (!firstTime || !secondTime) {
            return std::unexpected("invalid physical interval for refinement flux");
        }
        const auto begin = std::max({firstTime->beginSeconds, secondTime->beginSeconds, active.beginSeconds});
        const auto end = std::min({firstTime->beginSeconds + firstTime->durationSeconds,
                                   secondTime->beginSeconds + secondTime->durationSeconds, activeEnd});
        auto components = flux.components;
        std::ranges::sort(components, {}, &ComponentFluxDensity::component);
        if (std::ranges::adjacent_find(components, {}, &ComponentFluxDensity::component) != components.end()) {
            return std::unexpected("duplicate component in refinement flux");
        }
        if (begin >= end) {
            continue;
        }
        const auto [first, second] = std::minmax(flux.firstPoint, flux.secondPoint);
        const auto region = flux.contact ? flux.contact->region : world::volumeBounds(base->fields->extents[first]);
        const auto reading = contactReading(readings, base, first, region);
        if (!reading) {
            return std::unexpected(reading.error());
        }
        const double orientation = first == flux.firstPoint ? 1 : -1;
        std::erase_if(components, [](const auto& component) {
            return component.kilogramsPerSquareMeterSecond == 0;
        });
        for (auto& component : components) {
            component.kilogramsPerSquareMeterSecond *= orientation;
        }
        const auto& momentum = flux.momentumKilogramMetersPerSecondPerSquareMeterSecond;
        for (std::size_t patch = 0; patch < (*reading)->patches.size(); ++patch) {
            const auto& contact = (*reading)->patches[patch];
            if (contact.oppositePoint != second) {
                continue;
            }
            selected.push_back(
                {{first,
                  second,
                  begin,
                  end,
                  contact.areaSquareMeters,
                  (*reading)->exactCentroidsMeters[patch],
                  components,
                  orientedRate(flux.internalEnergyJoulesPerSquareMeterSecond, orientation),
                  orientedRate(flux.kineticEnergyJoulesPerSquareMeterSecond, orientation),
                  {orientedRate(momentum.coordinateX, orientation), orientedRate(momentum.coordinateY, orientation),
                   orientedRate(momentum.coordinateZ, orientation)}},
                 exactContactBounds((*reading)->exactPolygonsMeters[patch]),
                 (*reading)->exactPolygonsMeters[patch],
                 flux.contact.has_value()});
        }
    }
    return partitionContactFluxes(std::move(selected));
}
} // namespace derivean::simulation::transfer::detail
