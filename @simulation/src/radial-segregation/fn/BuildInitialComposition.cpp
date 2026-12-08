#include "radial-segregation/fn/BuildInitialComposition.hpp"

#include <algorithm>
#include <random>

namespace derivean::simulation::radialSegregation {

std::vector<double> buildInitialComposition(
    const RadialSegregationConfiguration& configuration, std::optional<std::uint64_t> seed
) {
    std::vector<double> fractions(configuration.shellCount, configuration.dispersedVolumeFraction);
    if (!seed) {
        return fractions;
    }
    // Equal-volume shells get a permutation of the largest symmetric admissible interval
    // about the prescribed mean. Permuting these values preserves each constituent's stock.
    const double halfRange = std::min(configuration.dispersedVolumeFraction, 1.0 - configuration.dispersedVolumeFraction);
    for (std::size_t shellIndex = 0; shellIndex < fractions.size(); ++shellIndex) {
        const double rank = (static_cast<double>(shellIndex) + 0.5) / static_cast<double>(fractions.size());
        fractions[shellIndex] = configuration.dispersedVolumeFraction + (2.0 * rank - 1.0) * halfRange;
    }
    std::mt19937_64 randomEngine(*seed);
    for (std::size_t remaining = fractions.size(); remaining > 1; --remaining) {
        // Explicit rejection mapping makes the permutation independent of standard-library shuffle implementations.
        const auto bound = static_cast<std::uint64_t>(remaining);
        const auto rejectionThreshold = (std::uint64_t{0} - bound) % bound;
        auto sample = randomEngine();
        while (sample < rejectionThreshold) {
            sample = randomEngine();
        }
        std::swap(fractions[remaining - 1], fractions[static_cast<std::size_t>(sample % bound)]);
    }
    return fractions;
}

} // namespace derivean::simulation::radialSegregation
