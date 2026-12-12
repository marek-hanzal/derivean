#include "chemistry/fn/InitialComposition.hpp"

#include "math/fn/DeterministicHash.hpp"

#include <numeric>

namespace derivean::simulation::chemistry {
namespace {

// Wang et al. (2018), table 1, mass parts per million. Unreported entries
// receive no allocation in this reduced basis. See docs/architecture.md.
constexpr std::array primitiveMantleAbundances{
    109.0,    // hydrogen
    109.0,    // carbon
    2.01,     // nitrogen
    443000.0, // oxygen
    19.2,     // fluorine
    2600.0,   // sodium
    223000.0, // magnesium
    22900.0,  // aluminium
    213000.0, // silicon
    82.4,     // phosphorus
    235.0,    // sulfur
    16.2,     // chlorine
    237.0,    // potassium
    24800.0,  // calcium
    1174.0,   // titanium
    84.6,     // vanadium
    2580.0,   // chromium
    1040.0,   // manganese
    63200.0,  // iron
    103.0,    // cobalt
    1900.0,   // nickel
    27.9,     // copper
    53.9,     // zinc
    0.0746,   // thorium
    0.0198,   // uranium
};
constexpr std::array liquidCoreAbundances{
    569.0,    // hydrogen
    7921.0,   // carbon
    93.0,     // nitrogen
    26600.0,  // oxygen
    0.0,      // fluorine
    1372.0,   // sodium
    588.0,    // magnesium
    0.0,      // aluminium
    49600.0,  // silicon
    2774.0,   // phosphorus
    18269.0,  // sulfur
    459.0,    // chlorine
    206.0,    // potassium
    0.0,      // calcium
    0.0,      // titanium
    122.0,    // vanadium
    6590.0,   // chromium
    3257.0,   // manganese
    828000.0, // iron
    2373.0,   // cobalt
    50600.0,  // nickel
    154.0,    // copper
    29.0,     // zinc
    0.0,      // thorium
    0.0,      // uranium
};
static_assert(primitiveMantleAbundances.size() == elementCount && liquidCoreAbundances.size() == elementCount);

double inheritedAbundance(std::uint64_t seed, std::uint64_t sample, Element element, double lowerError,
                          double upperError) noexcept {
    const double draw = math::sampleDeterministicSignedUnit(seed, sample);
    return primitiveMantleAbundances[element] + draw * (draw < 0.0 ? lowerError : upperError);
}

} // namespace

ElementMasses initialLiquidCore(double massKilograms) noexcept {
    auto elements = liquidCoreAbundances;
    const double scale = massKilograms / std::accumulate(elements.begin(), elements.end(), 0.0);
    for (double& mass : elements) {
        mass *= scale;
    }
    return elements;
}

ElementMasses initialPrimitiveMantle(double massKilograms, std::uint64_t seed) noexcept {
    auto elements = primitiveMantleAbundances;
    // Fixed draws 0 and 1 already orient the thermal dipole. The next three
    // represent retained volatiles, sampled once for the entire world.
    elements[hydrogen] = inheritedAbundance(seed, 2, hydrogen, 15.0, 15.0);
    elements[carbon] = inheritedAbundance(seed, 3, carbon, 39.0, 77.0);
    elements[nitrogen] = inheritedAbundance(seed, 4, nitrogen, 0.71, 1.42);
    const double retained = elements[hydrogen] + elements[carbon] + elements[nitrogen];
    const double remaining = std::accumulate(elements.begin(), elements.end(), 0.0) - retained;
    for (std::size_t index = 0; index < elementCount; ++index) {
        const bool sampled = index == hydrogen || index == carbon || index == nitrogen;
        const double scale = sampled ? 1.0 : (1.0e6 - retained) / remaining;
        elements[index] *= scale * 1.0e-6 * massKilograms;
    }
    return elements;
}

} // namespace derivean::simulation::chemistry
