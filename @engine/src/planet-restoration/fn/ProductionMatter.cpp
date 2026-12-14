#include "planet-restoration/fn/ProductionMatter.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "motion-balance/fn/IntegrateMotion.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>
#include <cmath>
#include <format>
#include <limits>

namespace derivean::engine::planetRestoration {
namespace {
namespace material = simulation::thermodynamics;
constexpr simulation::initialPlanet::Parameters initial;

std::expected<void, std::string> checkComponentMass(const world::MaterialFields& fields, double relativeTolerance) {
    world::CompensatedSum iron;
    world::CompensatedSum silicate;
    for (const auto& [component, kilograms] : fields.components) {
        if (component == material::ironComponent) {
            world::accumulate(iron, kilograms);
        } else if (component == material::forsteriteComponent) {
            world::accumulate(silicate, kilograms);
        } else {
            return std::unexpected(
                std::format("Unexpected production planet component {} at {} kg", component, kilograms));
        }
    }

    constexpr double expectedIron = initial.massKilograms * initial.ironMassFraction;
    constexpr double expectedSilicate = initial.massKilograms * initial.silicateMassFraction;
    const double actualIron = world::combined(iron);
    const double actualSilicate = world::combined(silicate);
    if (!(std::abs(actualIron - expectedIron) <= relativeTolerance * expectedIron &&
          std::abs(actualSilicate - expectedSilicate) <= relativeTolerance * expectedSilicate)) {
        return std::unexpected(std::format("Production planet component masses are Fe {:.17g} kg and Mg2SiO4 "
                                           "{:.17g} kg; S07 requires {:.17g} kg and {:.17g} kg within {:.17g} relative",
                                           actualIron, actualSilicate, expectedIron, expectedSilicate,
                                           relativeTolerance));
    }
    return {};
}

std::expected<void, std::string> checkLayerMass(const world::MaterialFields& fields,
                                                std::span<const std::size_t> layers, double relativeTolerance) {
    // S07 uniformCubeRootMass has q = (i / 4)^3. S08 preserves total mass per point. Lagrangian
    // motion preserves that same material and S09e distributes it among descendants of one layer.
    constexpr std::array shares{1, 7, 19, 37};
    std::array<world::CompensatedSum, shares.size()> totals{};
    for (std::size_t point = 0; point < layers.size(); ++point) {
        world::accumulate(totals.at(layers[point]),
                          world::componentMassKilograms(world::pointComponents(fields, point)));
    }
    for (std::size_t layer = 0; layer < totals.size(); ++layer) {
        const double actual = world::combined(totals[layer]);
        const double expected = initial.massKilograms * shares[layer] / 64;
        if (!(std::abs(actual - expected) <= relativeTolerance * expected)) {
            return std::unexpected(
                std::format("S08 layer {} retained {:.17g} kg, expected {:.17g} kg within {:.17g} relative", layer,
                            actual, expected, relativeTolerance));
        }
    }
    return {};
}

std::expected<void, std::string> checkQuietComposition(const world::MaterialFields& fields,
                                                       double restrictionRoundoff) {
    // The common shell and tetrahedron weights cancel in a fraction. Allow rounding in the two
    // mass products, their sum, the division and the final difference from the scenario input.
    const double absoluteRoundoff = 8 * std::numeric_limits<double>::epsilon() + restrictionRoundoff;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto components = world::pointComponents(fields, point);
        const double kilograms = world::componentMassKilograms(components);
        if (components.size() != 2 || components[0].component != material::ironComponent ||
            components[1].component != material::forsteriteComponent ||
            !(std::abs(components[0].kilograms / kilograms - initial.ironMassFraction) <= absoluteRoundoff &&
              std::abs(components[1].kilograms / kilograms - initial.silicateMassFraction) <= absoluteRoundoff)) {
            return std::unexpected(
                std::format("Zero mixing amplitude requires the S07 composition at point {}", point));
        }
    }
    return {};
}
} // namespace

std::expected<void, std::string> checkProductionMatter(const world::MaterialFields& fields,
                                                       std::span<const std::size_t> layers,
                                                       std::size_t initialPointCount, double mixingAmplitude) {
    if (simulation::thermal::hasThermodynamicFieldGradients(fields.fieldGradients)) {
        return std::unexpected("Production motion requires uniform component and internal energy densities");
    }
    if (fields.revision == 1 && world::hasMaterialFieldGradients(fields)) {
        return std::unexpected("Initial S08 matter cannot continue from spatial material gradients");
    }
    if (fields.revision == 1) {
        for (std::size_t point = 0; point < fields.momentumKilogramMetersPerSecond.size(); ++point) {
            const auto momentum = fields.momentumKilogramMetersPerSecond[point];
            if (momentum != world::Vector3Double{}) {
                return std::unexpected(
                    std::format("Production planet point {} must be at rest, got ({}, {}, {}) kg m/s", point,
                                momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ));
            }
        }
    }
    // Every subdivision adds at least one owner. Exact volume shares round once per child mass.
    // One epsilon per possible generation bounds the product of those half-epsilon errors.
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    const double restrictionRoundoff = static_cast<double>(fields.extents.size() - initialPointCount) * epsilon;
    const double relativeTolerance =
        simulation::hydrostatic::relativeLayerVolumeTolerance + 32 * epsilon + restrictionRoundoff;
    if (auto mass = checkComponentMass(fields, relativeTolerance); !mass) {
        return mass;
    }
    if (auto mass = checkLayerMass(fields, layers, relativeTolerance); !mass) {
        return mass;
    }
    if (mixingAmplitude == 0) {
        if (auto quiet = checkQuietComposition(fields, restrictionRoundoff); !quiet) {
            return quiet;
        }
    }
    // Finite S01 coefficients alone do not ensure representable kinetic energy or angular momentum.
    if (fields.revision != 1) {
        if (auto integral = simulation::motion::integrateMotion(fields); !integral) {
            return std::unexpected("Invalid motion integral. " + integral.error());
        }
    }
    return {};
}
} // namespace derivean::engine::planetRestoration
