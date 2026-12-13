#include "magma-outlet/fn/MagmaOutlets.hpp"

#include "magma-cooling/fn/CoolMagma.hpp"
#include "magma-source/fn/SeparateMagma.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::planet {
namespace {

using world::MagmaAmount;
using world::MagmaOutlet;

bool validStocks(const SilicateColumnState& columns, std::span<const MagmaOutlet> outlets) {
    const auto width = columns.heightMeters.size();
    const auto size = columns.massCounts.size();
    if (!width || !size || size % width || columns.energyCounts.size() != size ||
        columns.massKilograms.size() != size) {
        return false;
    }
    for (const auto& outlet : outlets) {
        if (outlet.cellIndex >= width || !(outlet.widthMeters > 0.) || !std::isfinite(outlet.widthMeters) ||
            outlet.liquid.mass <= 0 || outlet.liquid.internalEnergy <= 0) {
            return false;
        }
    }
    return true;
}

// Deliveries are ordered by time and marker. Several nonadjacent batches can debit the same host.
// Roll back the exact prefix on failure before publishing any kilogram projections.
bool adjustStocks(SilicateColumnState& columns, std::span<const MagmaOutlet> outlets, bool withdraw) {
    const auto firstSurface = columns.massCounts.size() - columns.heightMeters.size();
    std::size_t accepted{};
    for (const auto& outlet : outlets) {
        const auto index = firstSurface + outlet.cellIndex;
        auto& mass = columns.massCounts[index];
        auto& energy = columns.energyCounts[index];
        const auto& amount = outlet.liquid;
        MagmaAmount result;
        if (mass <= 0 || energy <= 0 ||
            __builtin_add_overflow(mass, withdraw ? -amount.mass : amount.mass, &result.mass) ||
            __builtin_add_overflow(energy, withdraw ? -amount.internalEnergy : amount.internalEnergy,
                                   &result.internalEnergy) ||
            result.mass <= 0 || result.internalEnergy <= 0) {
            break;
        }
        mass = result.mass;
        energy = result.internalEnergy;
        ++accepted;
    }
    for (const auto& outlet : outlets.first(accepted)) {
        const auto index = firstSurface + outlet.cellIndex;
        if (accepted != outlets.size()) {
            columns.massCounts[index] += withdraw ? outlet.liquid.mass : -outlet.liquid.mass;
            columns.energyCounts[index] += withdraw ? outlet.liquid.internalEnergy : -outlet.liquid.internalEnergy;
        } else {
            columns.massKilograms[index] = world::massKilograms({.mass = columns.massCounts[index]});
        }
    }
    return accepted == outlets.size();
}

std::optional<MagmaAmount> remainingLiquid(const MagmaOutlet& outlet, double wallKelvin,
                                           double conductivityWattsPerMeterKelvin, double densityKilogramsPerCubicMeter,
                                           double seconds) {
    auto retained = outlet.liquid;
    const double specificEnergy = world::specificEnergyJoulesPerKilogram(retained.internalEnergy, retained.mass);
    auto interval = silicateMeltingInterval(0.);
    if (!interval || !(wallKelvin >= 0.) || !std::isfinite(wallKelvin)) {
        return {};
    }

    // The outlet holds only liquid, carrying the full latent term (Spencer et al., 2020, equation 5).
    // For a small batch, rounding one energy count can place its inferred temperature below onset.
    const double temperatureKelvin =
        std::max(interval->solidusKelvin, (specificEnergy - silicateFusionEnergyJoulesPerKilogram) /
                                              silicateHeatCapacityJoulesPerKilogramKelvin);
    if (wallKelvin >= temperatureKelvin || seconds == 0. || conductivityWattsPerMeterKelvin == 0.) {
        return retained;
    }

    // Normalize the linear melt fraction (Nikolaou et al., 2019, equation 1) by its value at
    // separation. The effective liquidus is the initial temperature up to the bulk liquidus.
    // At the solidus only the latent term spans the phase change.
    interval->liquidusKelvin = std::min(interval->liquidusKelvin, temperatureKelvin);

    // Lebrun et al. (2013), section 2.2, equations 2–3. Take the secant to the batch's
    // equilibrium at the wall temperature, including any liquid still stable there.
    double equilibriumFraction{};
    if (wallKelvin > interval->solidusKelvin) {
        equilibriumFraction =
            wallKelvin >= interval->liquidusKelvin
                ? 1.
                : (wallKelvin - interval->solidusKelvin) / (interval->liquidusKelvin - interval->solidusKelvin);
    }
    const double wallEnergy = silicateHeatCapacityJoulesPerKilogramKelvin * wallKelvin +
                              silicateFusionEnergyJoulesPerKilogram * equilibriumFraction;
    const double excess = specificEnergy - wallEnergy;
    if (excess == 0.) {
        return retained;
    }
    const double capacity = excess / (temperatureKelvin - wallKelvin);
    const double diffusivity = conductivityWattsPerMeterKelvin / (densityKilogramsPerCubicMeter * capacity);
    if (!(diffusivity > 0.) || !std::isfinite(diffusivity)) {
        return {};
    }
    const auto retention = magmaHeatRetention(outlet.widthMeters, diffusivity, seconds);
    if (!retention || !(*retention >= 0. && *retention <= 1.)) {
        return {};
    }

    // Round the smaller energy once. A zero-count exchange must not separate an already
    // isolated liquid again, even if its temperature lies within the bulk melting interval.
    const double kilograms = world::massKilograms({.mass = retained.mass});
    const double lost = (1. - *retention) * excess;
    if (lost <= specificEnergy / 2.) {
        world::QuantityCount transfer{};
        if (!world::quantizeHeat(lost * kilograms, transfer) || transfer < 0 || transfer > retained.internalEnergy) {
            return {};
        }
        retained.internalEnergy -= transfer;
    } else if (!world::quantizeHeat((wallEnergy + *retention * excess) * kilograms, retained.internalEnergy)) {
        return {};
    }
    if (retained.internalEnergy == outlet.liquid.internalEnergy) {
        return retained;
    }
    const auto source = separateMagma(retained, *interval);
    if (!source) {
        return {};
    }
    return source->liquid;
}

} // namespace

bool reserveMagmaOutlets(SilicateColumnState& columns, const world::MagmaInventory& magma) {
    return magma.outlets.empty() || (validStocks(columns, magma.outlets) && adjustStocks(columns, magma.outlets, true));
}

bool releaseMagmaOutlets(SilicateColumnState& columns, world::MagmaInventory& magma, std::size_t oldCount,
                         double densityKilogramsPerCubicMeter, double seconds) {
    auto& outlets = magma.outlets;
    if (oldCount > outlets.size() || !(seconds >= 0.) || !std::isfinite(seconds) ||
        !(densityKilogramsPerCubicMeter > 0.) || !std::isfinite(densityKilogramsPerCubicMeter)) {
        return false;
    }
    if (outlets.empty()) {
        return true;
    }
    const double conductivity = columns.conductivityWattsPerMeterKelvin;
    if (!validStocks(columns, outlets)) {
        return false;
    }
    if (oldCount && (columns.temperatureKelvin.size() != columns.massCounts.size() || !(conductivity >= 0.) ||
                     !std::isfinite(conductivity))) {
        return false;
    }

    const auto firstSurface = columns.massCounts.size() - columns.heightMeters.size();
    auto released = magma.assimilated;
    std::vector<MagmaAmount> remaining;
    remaining.reserve(oldCount);
    for (std::size_t index = 0; index < oldCount; ++index) {
        const auto& outlet = outlets[index];
        const double wallKelvin = columns.temperatureKelvin[firstSurface + outlet.cellIndex];
        const auto liquid = remainingLiquid(outlet, wallKelvin, conductivity, densityKilogramsPerCubicMeter, seconds);
        if (!liquid) {
            return false;
        }
        if (liquid->mass > outlet.liquid.mass || liquid->internalEnergy > outlet.liquid.internalEnergy ||
            __builtin_add_overflow(released.mass, outlet.liquid.mass - liquid->mass, &released.mass) ||
            __builtin_add_overflow(released.internalEnergy, outlet.liquid.internalEnergy - liquid->internalEnergy,
                                   &released.internalEnergy)) {
            return false;
        }
        remaining.push_back(*liquid);
    }

    // Restore every original count once. The host now owns the frozen mass, its sensible
    // energy and all heat lost to the wall. Only the surviving liquid is reserved next time.
    if (!adjustStocks(columns, outlets, false)) {
        return false;
    }
    std::size_t written{};
    for (std::size_t index = 0; index < outlets.size(); ++index) {
        if (index < oldCount) {
            outlets[index].liquid = remaining[index];
        }
        if (outlets[index].liquid.mass) {
            outlets[written++] = outlets[index];
        }
    }
    outlets.resize(written);
    magma.assimilated = released;
    return true;
}

} // namespace derivean::simulation::planet
