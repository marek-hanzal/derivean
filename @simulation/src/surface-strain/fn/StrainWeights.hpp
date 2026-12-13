#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::simulation::planet::strain {

inline constexpr unsigned localWalls = 4;
inline constexpr unsigned maximumWalls = 3 * localWalls;
inline constexpr unsigned components = 6;
inline constexpr unsigned equations = components + localWalls;
using Projection = std::array<double, components>;
using WallProjections = std::array<Projection, maximumWalls>;
using System = std::array<std::array<double, equations + maximumWalls>, equations>;

// Higham (2002), Algorithm 14.4. One pivot sequence for all wall responses.
// Rows use unit directions and derivatives scaled by a cell width. Reject
// a pivot indistinguishable from roundoff in this dimensionless system.
[[nodiscard]] inline bool diagonalize(System& system) {
    for (unsigned column = 0; column < equations; ++column) {
        auto pivot = column;
        for (auto row = column + 1; row < equations; ++row) {
            if (std::abs(system[row][column]) > std::abs(system[pivot][column])) {
                pivot = row;
            }
        }
        std::swap(system[pivot], system[column]);
        const auto& selected = system[column];
        if (!(std::abs(selected[column]) > equations * std::numeric_limits<double>::epsilon())) {
            return false;
        }
        for (unsigned row = 0; row < equations; ++row) {
            if (row != column) {
                const double factor = system[row][column] / selected[column];
                for (auto entry = column + 1; entry < selected.size(); ++entry) {
                    system[row][entry] -= factor * selected[entry];
                }
            }
        }
    }
    return true;
}

// Peixoto & Barros (2014), section 2.5, with integrated spherical projections.
// Match the four own-wall transfers exactly. Fit the transverse walls by
// least squares to resolve spin and shear. Boyd & Vandenberghe (2018),
// equations 16.4–16.6 with the multipliers divided by two.
[[nodiscard]] inline bool fitWalls(const WallProjections& projections, unsigned count,
                                   const std::array<double, maximumWalls>& inverseMass, const Projection& scale,
                                   WallProjections& weights) {
    System system{};
    for (unsigned wall = 0; wall < count; ++wall) {
        const auto& direction = projections[wall];
        if (wall < localWalls) {
            const unsigned constraint = components + wall;
            for (unsigned component = 0; component < components; ++component) {
                system[constraint][component] = system[component][constraint] = direction[component];
            }
            system[constraint][equations + wall] = 1.;
        } else {
            for (unsigned row = 0; row < components; ++row) {
                for (unsigned column = 0; column < components; ++column) {
                    system[row][column] += direction[row] * direction[column];
                }
                system[row][equations + wall] = direction[row];
            }
        }
    }
    if (!diagonalize(system)) {
        return false;
    }
    for (unsigned wall = 0; wall < count; ++wall) {
        for (unsigned component = 0; component < components; ++component) {
            const auto& row = system[component];
            const double weight = row[equations + wall] / row[component] * scale[component] * inverseMass[wall];
            if (!std::isfinite(weight)) {
                return false;
            }
            weights[wall][component] = weight;
        }
    }
    return true;
}

} // namespace derivean::simulation::planet::strain
