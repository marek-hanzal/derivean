#include "plate-balance/fn/PlateBalance.hpp"

#include "surface-strain/schema/SurfaceStrainGeometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::simulation::planet {
namespace {

bool disconnected(const PlateResistance& resistance) {
    return resistance.eastEast == 0. && resistance.northNorth == 0. && resistance.shearShear == 0. &&
           resistance.eastNorth == 0. && resistance.eastShear == 0. && resistance.northShear == 0.;
}

bool validResistance(const PlateResistance& resistance) {
    const double scale = std::max({resistance.eastEast, resistance.northNorth, resistance.shearShear});
    if (!(scale > 0.) || !std::isfinite(scale)) {
        return false;
    }
    const double east = resistance.eastEast / scale;
    const double north = resistance.northNorth / scale;
    const double shear = resistance.shearShear / scale;
    const double coupling = resistance.eastNorth / scale;
    const double eastShear = resistance.eastShear / scale;
    const double northShear = resistance.northShear / scale;
    if (!(east >= 0. && north >= 0. && shear >= 0.)) {
        return false;
    }
    // All principal minors must be nonnegative. Allow product roundoff at a rank loss.
    constexpr double roundoff = 16. * std::numeric_limits<double>::epsilon();
    if (!(coupling * coupling <= (1. + roundoff) * east * north &&
          eastShear * eastShear <= (1. + roundoff) * east * shear &&
          northShear * northShear <= (1. + roundoff) * north * shear)) {
        return false;
    }
    const double diagonal = east * north * shear;
    const double determinant = diagonal + 2. * coupling * eastShear * northShear - east * northShear * northShear -
                               north * eastShear * eastShear - shear * coupling * coupling;
    return std::isfinite(determinant) && determinant >= -roundoff * diagonal;
}

std::array<double, 3> applyResistance(const PlateResistance& resistance, double east, double north, double shear) {
    return {resistance.eastEast * east + resistance.eastNorth * north + resistance.eastShear * shear,
            resistance.eastNorth * east + resistance.northNorth * north + resistance.northShear * shear,
            resistance.eastShear * east + resistance.northShear * north + resistance.shearShear * shear};
}

// Jacobi diagonal of D + sum Bᵀ K B. Each wall occurs once per stencil except for zero-weight padding.
bool prepareDiagonal(const SurfaceStrainGeometry& geometry, std::span<const PlateResistance> resistance,
                     std::span<const double> drag, std::span<double> inverseDiagonal) {
    std::ranges::copy(drag, inverseDiagonal.begin());
    for (std::size_t cell = 0; cell < resistance.size(); ++cell) {
        const auto& stencil = geometry.stencils[cell];
        if (disconnected(resistance[cell])) {
            continue;
        }
        if (!validResistance(resistance[cell])) {
            return false;
        }
        for (unsigned wall = 0; wall < stencil.edges.size(); ++wall) {
            const auto edge = stencil.edges[wall];
            if (edge >= drag.size()) {
                return false;
            }
            const auto& weights = stencil.weightsPerKilogram[wall];
            const auto [east, north, shear] = applyResistance(resistance[cell], weights[3], weights[4], weights[5]);
            inverseDiagonal[edge] += weights[3] * east + weights[4] * north + weights[5] * shear;
        }
    }
    for (auto& entry : inverseDiagonal) {
        entry = 1. / entry;
        if (!(entry > 0.) || !std::isfinite(entry)) {
            return false;
        }
    }
    return true;
}

// Gather only symmetric tangent strains, then distribute work through the transpose of the same stencil.
void addResistance(const SurfaceStrainGeometry& geometry, std::span<const PlateResistance> resistance,
                   std::span<const double> input, std::span<double> output) {
    for (std::size_t cell = 0; cell < resistance.size(); ++cell) {
        const auto& stencil = geometry.stencils[cell];
        // An exactly zero tensor contributes no work, including in the transverse walls.
        if (disconnected(resistance[cell])) {
            continue;
        }
        double east = 0., north = 0., shear = 0.;
        for (unsigned wall = 0; wall < stencil.edges.size(); ++wall) {
            const auto& weights = stencil.weightsPerKilogram[wall];
            const double rate = input[stencil.edges[wall]];
            east += weights[3] * rate;
            north += weights[4] * rate;
            shear += weights[5] * rate;
        }
        const auto [eastLoad, northLoad, shearLoad] = applyResistance(resistance[cell], east, north, shear);
        for (unsigned wall = 0; wall < stencil.edges.size(); ++wall) {
            const auto& weights = stencil.weightsPerKilogram[wall];
            output[stencil.edges[wall]] += weights[3] * eastLoad + weights[4] * northLoad + weights[5] * shearLoad;
        }
    }
}

// A stiff region can dominate the work even when its rates are small. Also check the
// unweighted rate imbalance D⁻¹r in kg/s, so independent low-drag regions remain resolved.
bool balancedRates(std::span<const double> residual, std::span<const double> drag,
                   std::span<const double> correctionKilogramsPerSecond, double squaredTolerance) {
    double imbalanceSquared = 0., correctionSquared = 0.;
    for (std::size_t edge = 0; edge < drag.size(); ++edge) {
        const double imbalance = residual[edge] / drag[edge];
        imbalanceSquared += imbalance * imbalance;
        correctionSquared += correctionKilogramsPerSecond[edge] * correctionKilogramsPerSecond[edge];
    }
    return std::isfinite(correctionSquared) && imbalanceSquared <= squaredTolerance * correctionSquared;
}

} // namespace

bool solvePlateBalance(const SurfaceStrainGeometry& geometry, std::span<const PlateResistance> resistance,
                       std::span<const double> drag, std::span<const double> requestedKilogramsPerSecond,
                       std::span<double> correctionKilogramsPerSecond, PlateBalanceWorkspace& workspace) {
    const auto edges = drag.size();
    if (!edges || geometry.stencils.size() != resistance.size() || 2 * resistance.size() != edges ||
        requestedKilogramsPerSecond.size() != edges || correctionKilogramsPerSecond.size() != edges) {
        return false;
    }
    for (std::size_t edge = 0; edge < edges; ++edge) {
        if (!(drag[edge] > 0.) || !std::isfinite(drag[edge]) || !std::isfinite(requestedKilogramsPerSecond[edge])) {
            return false;
        }
    }
    if (std::ranges::all_of(resistance, disconnected)) {
        std::ranges::fill(correctionKilogramsPerSecond, 0.);
        return true;
    }
    auto& [inverseDiagonal, forcing, residual, direction, product] = workspace;
    inverseDiagonal.resize(edges);
    if (!prepareDiagonal(geometry, resistance, drag, inverseDiagonal)) {
        return false;
    }
    forcing.assign(edges, 0.);
    addResistance(geometry, resistance, requestedKilogramsPerSecond, forcing);
    std::ranges::fill(correctionKilogramsPerSecond, 0.);
    residual.resize(edges);
    direction.resize(edges);
    product.resize(edges);
    double previousResidualWatts = 0.;
    bool nonzero = false;
    for (std::size_t edge = 0; edge < edges; ++edge) {
        nonzero |= forcing[edge] != 0.;
        residual[edge] = -forcing[edge];
        direction[edge] = inverseDiagonal[edge] * residual[edge];
        previousResidualWatts += residual[edge] * direction[edge];
    }
    if (!nonzero) {
        return true;
    }

    const auto multiply = [&](std::span<const double> input) {
        for (std::size_t edge = 0; edge < edges; ++edge) {
            product[edge] = drag[edge] * input[edge];
        }
        addResistance(geometry, resistance, input, product);
    };
    // Barrett et al. (1994), figure 2.5 and §3.2. Only a verified residual accepts a solution.
    // For A >= D > 0, errorᵀ D error <= residualᵀ D⁻¹ residual. Both sides are watts.
    constexpr double relativeTolerance = 1.e-8;
    constexpr double squaredTolerance = relativeTolerance * relativeTolerance;
    // Allow refinement on very small systems. Bound work even if binary64 cannot resolve the drag.
    // The ceiling allows four times the 1024-step budget for the 1e41 Pa s m³, 0.01 W/(kg/s)² control.
    const std::size_t maximumIterations = std::clamp<std::size_t>(2 * edges, 32, 4096);
    for (std::size_t iteration = 0; iteration < maximumIterations; ++iteration) {
        multiply(direction);
        double curvature = 0.;
        for (std::size_t edge = 0; edge < edges; ++edge) {
            curvature += direction[edge] * product[edge];
        }
        if (!(curvature > 0.)) {
            return false;
        }
        const double step = previousResidualWatts / curvature;
        if (!(step > 0.) || !std::isfinite(step)) {
            return false;
        }
        double weightedResidualWatts = 0., errorBoundWatts = 0., correctionWatts = 0.;
        for (std::size_t edge = 0; edge < edges; ++edge) {
            correctionKilogramsPerSecond[edge] += step * direction[edge];
            residual[edge] -= step * product[edge];
            const double correction = correctionKilogramsPerSecond[edge];
            const double remainder = residual[edge];
            correctionWatts += correction * correction * drag[edge];
            errorBoundWatts += remainder * remainder / drag[edge];
            weightedResidualWatts += remainder * remainder * inverseDiagonal[edge];
        }
        const double budgetWatts = squaredTolerance * correctionWatts;
        if (!(budgetWatts > 0.) || !std::isfinite(correctionWatts) || !std::isfinite(errorBoundWatts)) {
            return false;
        }
        if (errorBoundWatts <= budgetWatts &&
            balancedRates(residual, drag, correctionKilogramsPerSecond, squaredTolerance)) {
            // Preserve a small right-hand side under near-rigid rotation. Never form B(request + correction).
            multiply(correctionKilogramsPerSecond);
            errorBoundWatts = 0.;
            weightedResidualWatts = 0.;
            for (std::size_t edge = 0; edge < edges; ++edge) {
                residual[edge] = -forcing[edge] - product[edge];
                direction[edge] = inverseDiagonal[edge] * residual[edge];
                weightedResidualWatts += residual[edge] * direction[edge];
                errorBoundWatts += residual[edge] * residual[edge] / drag[edge];
            }
            if (errorBoundWatts <= budgetWatts &&
                balancedRates(residual, drag, correctionKilogramsPerSecond, squaredTolerance)) {
                return true;
            }
            // Roundoff broke conjugacy. Restart from the directly evaluated residual.
        } else {
            const double ratio = weightedResidualWatts / previousResidualWatts;
            for (std::size_t edge = 0; edge < edges; ++edge) {
                direction[edge] = inverseDiagonal[edge] * residual[edge] + ratio * direction[edge];
            }
        }
        previousResidualWatts = weightedResidualWatts;
    }
    return false;
}

} // namespace derivean::simulation::planet
