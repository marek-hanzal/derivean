#include "interaction-execution/fn/MakeInteractionFluxLaw.hpp"

#include <algorithm>
#include <cstdint>
#include <ranges>

namespace derivean::engine::interaction::detail {
namespace {
bool hasSelectedContact(std::span<const simulation::InteractionNeighborhood> neighborhoods, std::uint32_t owner,
                        std::uint32_t opposite, const world::SpaceBox& region) {
    // All reads for an owner are contiguous in the canonical query order.
    const auto ownerReadings = std::ranges::equal_range(neighborhoods, owner, {}, [](const auto& neighborhood) {
        return neighborhood.query.owner;
    });
    return std::ranges::any_of(ownerReadings, [&](const auto& neighborhood) {
        const auto& support = neighborhood.query.supportMeters;
        return support.lowerMeters == region.lowerMeters && support.upperMeters == region.upperMeters &&
               std::ranges::find(neighborhood.contacts.patches, opposite, &world::MatterContactPatch::oppositePoint) !=
                   neighborhood.contacts.patches.end();
    });
}
} // namespace

std::expected<void, std::string> validateInteractionFluxSelections(
    const world::MatterView& source, std::span<const simulation::InteractionNeighborhood> neighborhoods,
    const simulation::refinement::RefinementFluxBatch& batch) {
    for (const auto& flux : batch.fluxes) {
        if (!flux.contact || flux.contact->source != source) {
            return std::unexpected("interaction flux requires a contact selection from the current matter view");
        }
        if (!hasSelectedContact(neighborhoods, flux.firstPoint, flux.secondPoint, flux.contact->region) &&
            !hasSelectedContact(neighborhoods, flux.secondPoint, flux.firstPoint, flux.contact->region)) {
            return std::unexpected("interaction flux contact crop was not read for either endpoint");
        }
    }
    return {};
}
} // namespace derivean::engine::interaction::detail
