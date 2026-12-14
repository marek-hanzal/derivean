#include "refinement-flux/fn/CheckKineticFlux.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "refinement-flux/constant/RefinementFluxTolerance.hpp"
#include "refinement-flux/fn/EncloseReciprocalDensity.hpp"
#include "refinement-flux/fn/FluxEnclosureOperations.hpp"
#include "refinement-flux/schema/FluxEnclosure.hpp"
#include "refinement-flux/schema/FluxKineticState.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
namespace {
using world::ExactMaterialFieldNumber;
using world::ExactPosition;

FluxEnclosure boundVariance(const std::array<ExactMaterialFieldNumber, 4>& densities,
                            const std::array<ExactPosition, 4>& residuals, const ExactMaterialFieldNumber& volume) {
    ExactPosition sum;
    ExactMaterialFieldNumber squares = 0, convexBound = 0;
    for (std::size_t corner = 0; corner < densities.size(); ++corner) {
        const auto square = world::faceDotProduct(residuals[corner], residuals[corner]);
        squares += square;
        if (densities[corner] > 0) {
            convexBound += square / densities[corner];
        }
        for (std::size_t axis = 0; axis < sum.size(); ++axis) {
            sum[axis] += residuals[corner][axis];
        }
    }
    const ExactMaterialFieldNumber quadraticIntegral = volume * (squares + world::faceDotProduct(sum, sum)) / 40;
    const auto [minimum, maximum] = std::ranges::minmax(densities);
    FluxEnclosure bounds{quadraticIntegral / maximum, volume * convexBound / 8};
    if (minimum > 0) {
        bounds.upper = std::min(bounds.upper, ExactMaterialFieldNumber{quadraticIntegral / minimum});
    }
    return bounds;
}

FluxEnclosure integrateVariance(const std::array<ExactMaterialFieldNumber, 4>& densities,
                                const std::array<ExactPosition, 4>& residuals, const ExactMaterialFieldNumber& volume,
                                unsigned precisionBits) {
    FluxEnclosure result;
    for (std::size_t first = 0; first < densities.size(); ++first) {
        for (std::size_t second = first; second < densities.size(); ++second) {
            const auto product = world::faceDotProduct(residuals[first], residuals[second]);
            if (product != 0) {
                result = addEnclosures(
                    result, scaleEnclosure(encloseReciprocalDensity(densities, first, second, precisionBits), product));
            }
        }
    }
    // Combine symmetry for the off-diagonal terms and repeated weights for the diagonal.
    return scaleEnclosure(result, 6 * volume);
}

} // namespace

FluxEnclosure encloseKineticFlux(const FluxKineticState& state, const ExactMaterialFieldNumber& volume) {
    const auto& densities = state.densities;
    const auto& momentum = state.momentum;
    const ExactMaterialFieldNumber bulkEnergy = world::faceDotProduct(momentum, momentum) / (2 * state.mass);
    auto residuals = state.momentumDensities;
    for (std::size_t axis = 0; axis < momentum.size(); ++axis) {
        const ExactMaterialFieldNumber velocity = momentum[axis] / state.mass;
        for (std::size_t corner = 0; corner < densities.size(); ++corner) {
            residuals[corner][axis] -= velocity * densities[corner];
        }
    }
    auto variance = boundVariance(densities, residuals, volume);
    for (const unsigned precisionBits : {128U, 256U, 512U, 1024U}) {
        if (variance.upper - variance.lower <=
            (bulkEnergy + variance.lower) / (64 * relativeBalanceToleranceDenominator)) {
            break;
        }
        const auto tighter = integrateVariance(densities, residuals, volume, precisionBits);
        variance.lower = std::max(variance.lower, tighter.lower);
        variance.upper = std::min(variance.upper, tighter.upper);
    }
    return addEnclosures(variance, {bulkEnergy, bulkEnergy});
}

std::expected<void, std::string> checkKineticFlux(const FluxEnclosure& before, const FluxEnclosure& after,
                                                  const ExactMaterialFieldNumber& expectedChange,
                                                  const ExactMaterialFieldNumber& absoluteContributions) {
    const ExactMaterialFieldNumber lower = after.lower - before.upper - expectedChange;
    const ExactMaterialFieldNumber upper = after.upper - before.lower - expectedChange;
    const ExactMaterialFieldNumber budget =
        (before.lower + after.lower + absoluteContributions) / relativeBalanceToleranceDenominator;
    if (lower > upper || lower < -budget || upper > budget) {
        return std::unexpected("resolved kinetic energy change violates the supplied flux or exchange");
    }
    return {};
}
} // namespace derivean::simulation::transfer::detail
