#include "refinement-flux/fn/CheckKineticFlux.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/constant/RefinementFluxTolerance.hpp"
#include "refinement-flux/fn/EncloseReciprocalDensity.hpp"
#include "refinement-flux/fn/FluxEnclosureOperations.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/FluxEnclosure.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <expected>
#include <optional>
#include <string>
#include <utility>

namespace derivean::simulation::transfer::detail {
namespace {
using world::ExactMaterialFieldNumber;
using world::ExactPosition;

constexpr std::array momentumQuantities{world::MaterialFieldQuantity::momentumX,
                                        world::MaterialFieldQuantity::momentumY,
                                        world::MaterialFieldQuantity::momentumZ};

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

FluxEnclosure kineticEnergy(const world::MaterialPointInput& material, const RefinementFluxBasis& basis) {
    ExactMaterialFieldNumber mass = 0;
    ExactPosition massGradient;
    for (const auto& component : material.components) {
        mass += world::rationalCoordinate(component.kilograms);
        const auto gradient = world::exactMaterialFieldPosition(world::fieldGradient(
            material.fieldGradients, world::MaterialFieldQuantity::componentMass, component.component));
        for (std::size_t axis = 0; axis < gradient.size(); ++axis) {
            massGradient[axis] += gradient[axis];
        }
    }
    const auto momentum = world::exactMaterialFieldPosition(material.momentumKilogramMetersPerSecond);
    const auto& volume = basis.geometry.volumeCubicMeters;
    const ExactMaterialFieldNumber bulkEnergy = world::faceDotProduct(momentum, momentum) / (2 * mass);
    std::array<ExactMaterialFieldNumber, 4> densities;
    std::array<ExactPosition, 4> residuals;
    for (std::size_t corner = 0; corner < densities.size(); ++corner) {
        densities[corner] = mass / volume + world::faceDotProduct(massGradient, basis.cornerOffsets[corner]);
    }
    for (std::size_t axis = 0; axis < momentum.size(); ++axis) {
        const auto gradient =
            world::exactMaterialFieldPosition(world::fieldGradient(material.fieldGradients, momentumQuantities[axis]));
        const ExactMaterialFieldNumber velocity = momentum[axis] / mass;
        for (std::size_t corner = 0; corner < densities.size(); ++corner) {
            residuals[corner][axis] = momentum[axis] / volume +
                                      world::faceDotProduct(gradient, basis.cornerOffsets[corner]) -
                                      velocity * densities[corner];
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
} // namespace

std::expected<void, std::string> checkKineticFlux(const world::MaterialPointInput& before,
                                                  const world::MaterialPointInput& after,
                                                  const RefinementFluxBasis& basis,
                                                  const AffineFluxChange& kineticEnergyChange,
                                                  std::optional<FluxEnclosure>& previousEnergy) {
    if (!previousEnergy) {
        previousEnergy = kineticEnergy(before, basis);
    }
    const auto& beforeEnergy = *previousEnergy;
    auto afterEnergy = kineticEnergy(after, basis);
    const ExactMaterialFieldNumber lower = afterEnergy.lower - beforeEnergy.upper - kineticEnergyChange.amount;
    const ExactMaterialFieldNumber upper = afterEnergy.upper - beforeEnergy.lower - kineticEnergyChange.amount;
    const ExactMaterialFieldNumber budget =
        (beforeEnergy.lower + afterEnergy.lower + kineticEnergyChange.absoluteContributions) /
        relativeBalanceToleranceDenominator;
    if (lower > upper || lower < -budget || upper > budget) {
        return std::unexpected("resolved kinetic energy change violates the supplied flux or exchange");
    }
    previousEnergy = std::move(afterEnergy);
    return {};
}
} // namespace derivean::simulation::transfer::detail
