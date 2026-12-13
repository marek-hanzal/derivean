#include "magma-source/fn/SeparateMagma.hpp"

#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-flux/fn/Proportion.hpp"

#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::simulation::planet {
namespace {

using world::MagmaAmount;
using world::QuantityCount;
using world::UnsignedCount;

std::optional<QuantityCount> liquidMassCounts(QuantityCount mass, double fraction) noexcept {
    if (fraction == 0.) {
        return 0;
    }
    if (fraction == 1.) {
        return mass;
    }
    if (!(fraction > 0. && fraction < 1.)) {
        return {};
    }
    // Preserve the binary64 fraction exactly without projecting the stock to kilograms.
    // The dry silicate interval spans less than 2^21 J/kg and starts above 2^20 J/kg.
    // One energy step above onset therefore gives at least 2^-53 of the stock.
    constexpr int digits = std::numeric_limits<double>::digits;
    int exponent{};
    const double significand = std::frexp(fraction, &exponent);
    const auto shift = static_cast<unsigned>(digits - exponent);
    if (shift >= std::numeric_limits<UnsignedCount>::digits) {
        return {};
    }
    const auto numerator = static_cast<std::uint64_t>(std::ldexp(significand, digits));
    return world::flux::proportion(mass, numerator, UnsignedCount{1} << shift);
}

std::optional<QuantityCount> latentEnergyCounts(QuantityCount liquidMass) noexcept {
    // 400000 / 2^18 energy counts per mass count. Split before multiplying
    // so the product fits even at planetary scales. The whole term is even,
    // preserving ties to even when rounding the remainder.
    constexpr auto fusion = static_cast<std::int64_t>(silicateFusionEnergyJoulesPerKilogram);
    static_assert(fusion == silicateFusionEnergyJoulesPerKilogram && fusion % 2 == 0);
    constexpr QuantityCount scale =
        UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits - world::internalEnergyFractionBits);
    const auto remainder = world::flux::proportion(fusion, liquidMass % scale, scale);
    QuantityCount whole{}, latent{};
    if (__builtin_mul_overflow(liquidMass / scale, fusion, &whole) ||
        __builtin_add_overflow(whole, remainder, &latent)) {
        return {};
    }
    return latent;
}

} // namespace

std::optional<MagmaSource> separateMagma(MagmaAmount retained, double pressurePascals) noexcept {
    const auto interval = silicateMeltingInterval(pressurePascals);
    return interval ? separateMagma(retained, *interval) : std::nullopt;
}

std::optional<MagmaSource> separateMagma(MagmaAmount retained, const SilicateMeltingInterval& interval) noexcept {
    if (!(interval.solidusKelvin >= 0. && interval.solidusKelvin <= interval.liquidusKelvin) ||
        !std::isfinite(interval.liquidusKelvin) || retained.mass < 0 || retained.internalEnergy < 0 ||
        (!retained.mass && retained.internalEnergy)) {
        return {};
    }
    if (!retained.mass) {
        return MagmaSource{.solidusKelvin = interval.solidusKelvin};
    }
    const auto state =
        silicateThermalState(world::specificEnergyJoulesPerKilogram(retained.internalEnergy, retained.mass), interval);
    if (!state) {
        return {};
    }
    MagmaSource source{{}, state->temperatureKelvin, state->meltMassFraction, state->solidusKelvin};
    const auto mass = liquidMassCounts(retained.mass, state->meltMassFraction);
    if (!mass) {
        return {};
    }
    if (!*mass) {
        return source;
    }
    if (*mass == retained.mass) {
        source.liquid = retained;
        return source;
    }

    // Spencer et al. (2020), equation 5, with the fixed-volume dry silicate reference.
    // Only the liquid carries latent heat. Share the actual remaining sensible
    // energy by mass so the solid keeps cT and the two counts close exactly.
    const auto latent = latentEnergyCounts(*mass);
    if (!latent || *latent > retained.internalEnergy) {
        return {};
    }
    const auto sensible = world::flux::proportion(retained.internalEnergy - *latent, *mass, retained.mass);
    source.liquid = {*mass, *latent + sensible};
    if (source.liquid.internalEnergy <= 0 || source.liquid.internalEnergy >= retained.internalEnergy) {
        return {};
    }
    return source;
}

std::optional<MagmaAmount> takeMagma(MagmaAmount liquid, QuantityCount mass) noexcept {
    if (mass < 0 || mass > liquid.mass || liquid.internalEnergy < 0 ||
        ((liquid.mass == 0) != (liquid.internalEnergy == 0))) {
        return {};
    }
    if (!mass) {
        return MagmaAmount{};
    }
    if (mass == liquid.mass) {
        return liquid;
    }
    const auto energy = world::flux::proportion(liquid.internalEnergy, mass, liquid.mass);
    if (!energy || energy == liquid.internalEnergy) {
        return {};
    }
    return MagmaAmount{mass, energy};
}

} // namespace derivean::simulation::planet
