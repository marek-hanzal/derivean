#pragma once

#include <cstddef>
#include <span>

namespace derivean::simulation::convection {

// Eliminate from the surface down. Each eliminated row contributes a
// positive equivalent mass to its neighbour. This avoids subtracting two
// nearly equal diagonal terms when many turnovers fit inside one step.
template <typename Reservoir, typename Blend>
void exchange(std::span<Reservoir> column, std::span<const double> masses, std::span<const double> transfers,
              std::span<double> fractions, Blend blend) noexcept {
    double combinedMass = masses.front();
    for (std::size_t face = 0; face < transfers.size(); ++face) {
        const double transfer = transfers[face];
        const double fraction = transfer / (combinedMass + transfer);
        fractions[face] = fraction;
        const double carriedMass = combinedMass * fraction;
        combinedMass = masses[face + 1] + carriedMass;
        if (carriedMass > 0.0) {
            blend(column[face + 1], column[face], carriedMass / combinedMass);
        }
    }
    for (std::size_t end = transfers.size(); end > 0; --end) {
        if (fractions[end - 1] > 0.0) {
            blend(column[end - 1], column[end], fractions[end - 1]);
        }
    }
}

} // namespace derivean::simulation::convection
