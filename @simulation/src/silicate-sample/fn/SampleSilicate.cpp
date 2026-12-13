#include "silicate-sample/fn/SampleSilicate.hpp"

#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-material/fn/TransportedStock.hpp"

#include <cmath>

namespace derivean::simulation::planet {
namespace {

bool includePortion(SilicateThermalState& mean, double& totalWeight, const world::MaterialBalance& balance,
                    double pressurePascals, double relativeSupport) {
    const double mass = world::massKilograms(balance);
    if (!(mass > 0.)) {
        return false;
    }
    const auto state = silicateThermalState(
        world::specificEnergyJoulesPerKilogram(balance.internalEnergy, balance.mass), pressurePascals);
    const double weight = mass / relativeSupport;
    const double combinedWeight = totalWeight + weight;
    if (!state || !(weight > 0.) || !std::isfinite(combinedWeight)) {
        return false;
    }
    if (totalWeight == 0.) {
        // Preserve a single reading exactly. Both melting limits depend only on the common pressure.
        mean = *state;
    } else {
        // Interpolate from the heavier side so a tiny contribution cannot round the fraction to one.
        const auto combine = [&](double previous, double incoming) {
            return weight <= totalWeight ? std::lerp(previous, incoming, weight / combinedWeight)
                                         : std::lerp(incoming, previous, totalWeight / combinedWeight);
        };
        mean.temperatureKelvin = combine(mean.temperatureKelvin, state->temperatureKelvin);
        mean.meltMassFraction = combine(mean.meltMassFraction, state->meltMassFraction);
    }
    totalWeight = combinedWeight;
    return true;
}

} // namespace

bool isDrySilicate(const world::MaterialInventory& inventory, const world::MaterialIdentity& identity,
                   const world::MaterialPortion& portion) {
    if (identity.name != "silicate" || identity.version != 1 || portion.composition >= inventory.compositions.size()) {
        return false;
    }
    const auto& fractions = inventory.compositions[portion.composition].massFractions;
    return fractions.size() == 1 && fractions.front().first == identity.name && fractions.front().second == 1.;
}

std::optional<SilicateThermalState> sampleSilicate(const world::MaterialView& view, double pressurePascals) {
    if (!view.inventory || !view.block || view.portions.empty() ||
        (view.state != world::MaterialState::Single && view.state != world::MaterialState::Mixture) ||
        view.inventory->layouts.contains(view.owner) || view.inventory->partIndex.contains(view.owner)) {
        return {};
    }
    SilicateThermalState mean{};
    double totalWeight = 0.;
    for (std::size_t index = 0; index < view.portions.size(); ++index) {
        const auto& portion = view.portions[index];
        // The entire volume is shared, so the common support cancels from the weights.
        if (world::isAdvected(portion) ||
            !isDrySilicate(*view.inventory, world::definitionAt(view, index).identity, portion) ||
            !includePortion(mean, totalWeight, portion.balance, pressurePascals, 1.)) {
            return {};
        }
    }
    return mean;
}

std::optional<SilicateThermalState> sampleSilicate(const world::MaterialInventory& inventory,
                                                   const world::MaterialRegion& region, double pressurePascals) {
    if (region.owners.empty() ||
        (region.state != world::MaterialState::Single && region.state != world::MaterialState::Mixture)) {
        return {};
    }
    SilicateThermalState mean{};
    double totalWeight = 0.;
    for (const auto& owner : region.owners) {
        const double support = world::portionSupportCubicMeters(inventory, owner);
        if (!(support > 0.) || !std::isfinite(support)) {
            return {};
        }
        const auto portion = world::portionAt(inventory, owner);
        if (!isDrySilicate(inventory, world::identityAt(inventory, owner), portion) ||
            !includePortion(mean, totalWeight, portion.balance, pressurePascals, support)) {
            return {};
        }
    }
    return mean;
}

} // namespace derivean::simulation::planet
