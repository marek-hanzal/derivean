#include "planet-restoration/fn/ProductionMatter.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <cmath>
#include <format>
#include <limits>

namespace derivean::engine::planetRestoration {
namespace {
namespace material = simulation::thermodynamics;
constexpr simulation::initialPlanet::Parameters initial;

std::expected<void, std::string> checkComponentMass(const world::MaterialFields& fields) {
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

    // S07 enforces the S06 projection budget and S08 spends at most 16 epsilons. This graph has one
    // subdivision with exact volume shares and one rounding per child mass. Another 16 epsilons
    // cover restriction, compensated totals and composition of the relative budgets.
    constexpr double relativeTolerance =
        simulation::hydrostatic::relativeLayerVolumeTolerance + 32 * std::numeric_limits<double>::epsilon();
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

std::expected<void, std::string> checkQuietComposition(const world::MaterialFields& fields) {
    // The common shell and tetrahedron weights cancel in a fraction. Allow rounding in the two
    // mass products, their sum, the division and the final difference from the scenario input.
    constexpr double absoluteRoundoff = 8 * std::numeric_limits<double>::epsilon();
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

std::expected<void, std::string> checkProductionMatter(const world::MaterialFields& fields, double mixingAmplitude) {
    if (world::hasMaterialFieldGradients(fields)) {
        return std::unexpected("The production planet graph cannot continue from spatial material gradients");
    }
    for (std::size_t point = 0; point < fields.momentumKilogramMetersPerSecond.size(); ++point) {
        const auto momentum = fields.momentumKilogramMetersPerSecond[point];
        if (momentum != world::Vector3Double{}) {
            return std::unexpected(std::format("Production planet point {} must be at rest, got ({}, {}, {}) kg m/s",
                                               point, momentum.coordinateX, momentum.coordinateY,
                                               momentum.coordinateZ));
        }
    }
    if (auto mass = checkComponentMass(fields); !mass) {
        return mass;
    }
    if (mixingAmplitude == 0) {
        return checkQuietComposition(fields);
    }
    return {};
}
} // namespace derivean::engine::planetRestoration
