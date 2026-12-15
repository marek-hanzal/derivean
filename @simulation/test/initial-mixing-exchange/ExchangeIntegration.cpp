#include "SimulationTestSupport.hpp"
#include "gravity/fn/Gravity.hpp"
#include "initial-mixing-exchange/fn/Exchange.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>
#include <format>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {
using namespace thermodynamics;

template <typename Point>
world::MaterialPointInput input(const Point& point, double volumeCubicMeters, double distanceMeters) {
    const world::MaterialVolume extent{{world::Vector3Double{distanceMeters, 0, 0},
                                        {distanceMeters + 1, 0, 0},
                                        {distanceMeters, 1, 0},
                                        {distanceMeters, 0, 6 * volumeCubicMeters}}};
    return {extent,
            {{ironComponent, point.ironKilograms}, {forsteriteComponent, point.silicateKilograms}},
            point.internalEnergyJoules,
            {}};
}

gravity::GravityMechanics mechanics(const std::array<world::MaterialPointInput, 2>& points) {
    const auto fields = world::assembleMaterialFields(points, 0);
    if (!fields) {
        throw std::runtime_error(fields.error());
    }
    const auto field = gravity::assembleGravityField(*fields);
    if (!field) {
        throw std::runtime_error(field.error());
    }
    auto result = gravity::gravityMechanics(*field);
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return std::move(*result);
}

void checkGravity(int& failures, const gravity::GravityMechanics& before, const gravity::GravityMechanics& after) {
    requireSimulationCondition(
        failures,
        before.field->massesKilograms == after.field->massesKilograms &&
            before.potentialEnergyJoules == after.potentialEnergyJoules && before.potentialEnergyJoules < 0,
        std::format("10 kg at fixed volume | gravitational energy expected {} J exactly, got {} J",
                    before.potentialEnergyJoules, after.potentialEnergyJoules)
            .c_str());
    for (std::uint32_t point = 0; point < 2; ++point) {
        const auto& original = before.volumes.at(point);
        const auto& updated = after.volumes.at(point);
        const auto density = [&](const gravity::GravityView& field) {
            return world::pointProperties(*field->fields, point).densityKilogramsPerCubicMeter;
        };
        requireSimulationCondition(
            failures,
            density(before.field) == density(after.field) && original.selfEnergyJoules == updated.selfEnergyJoules &&
                original.meanAccelerationMetersPerSecondSquared == updated.meanAccelerationMetersPerSecondSquared &&
                original.forceNewtons == updated.forceNewtons &&
                original.torqueAboutCentroidNewtonMeters == updated.torqueAboutCentroidNewtonMeters,
            std::format("Point {} retains exact S01 density and S05 volume mechanics", point).c_str());
    }
}

ThermodynamicState source(const ComponentLaw& law, double pressurePascals, double temperatureKelvin) {
    const world::ComponentMass mass[]{{law.component, 1000}};
    const auto result = evaluateAtPressureAndTemperature(mass, std::span{&law, 1}, pressurePascals, temperatureKelvin);
    if (!result) {
        throw std::runtime_error(std::format("Component {} at {} Pa and {} K | {}", law.component, pressurePascals,
                                             temperatureKelvin, result.error().reason));
    }
    return *result;
}

void checkRecovery(int& failures) {
    const std::array laws{ironLaw(), forsteriteLaw()};
    const std::array states{source(laws[0], 20e9, 2600), source(laws[1], 40e9, 3000)};
    const double ironEnergy = states[0].internalEnergyJoules;
    const double silicateEnergy = states[1].internalEnergyJoules;
    const initialMixing::Inventory inventories[]{{1000, 0, ironEnergy, ironEnergy / 1000, 0},
                                                 {0, 1000, silicateEnergy, 0, silicateEnergy / 1000}};
    const std::array original{input(inventories[0], states[0].volumeCubicMeters, 0),
                              input(inventories[1], states[1].volumeCubicMeters, 3)};
    const auto before = mechanics(original);
    for (double kilograms : {10.0, 1000.0}) {
        const initialMixing::Request requests[]{{0, 1, kilograms}};
        const auto result = initialMixing::exchange(inventories, requests);
        if (!result) {
            throw std::runtime_error(result.error());
        }
        const std::array candidate{input(result->at(0), states[0].volumeCubicMeters, 0),
                                   input(result->at(1), states[1].volumeCubicMeters, 3)};
        if (kilograms == 10) {
            checkGravity(failures, before, mechanics(candidate));
        }
        const double transferred = kilograms / 1000;
        for (std::size_t point = 0; point < states.size(); ++point) {
            const auto& previous = states[point];
            const auto& current = candidate[point];
            const auto inputs = std::format("Point {} after {} kg at {} m³ and {} J", point, kilograms,
                                            previous.volumeCubicMeters, current.internalEnergyJoules);
            // Independent mixture of whole-source energies. Allow division of both source values,
            // two weighted products and addition, including the final binary64 rounding.
            const double expected = (1 - transferred) * previous.internalEnergyJoules +
                                    transferred * states[1 - point].internalEnergyJoules;
            requireSimulationNear(
                failures, inputs.c_str(), current.internalEnergyJoules, expected,
                4 * std::numeric_limits<double>::epsilon() * (std::abs(ironEnergy) + std::abs(silicateEnergy)), "J");
            const auto recovered = recoverFromVolumeAndEnergy(current.components, laws, previous.volumeCubicMeters,
                                                              current.internalEnergyJoules);
            if (kilograms == 10) {
                requireSimulationCondition(failures,
                                           recovered && recovered->components.size() == 2 &&
                                               recovered->pressurePascals != previous.pressurePascals &&
                                               recovered->temperatureKelvin != previous.temperatureKelvin,
                                           (inputs + (recovered ? " | both components in a new equilibrium"
                                                                : " | " + recovered.error().reason))
                                               .c_str());
            } else if (point == 0) {
                requireSimulationCondition(
                    failures, !recovered && recovered.error().failure == ThermodynamicFailure::unsupportedState,
                    (inputs + (recovered ? " | unexpectedly admissible" : " | " + recovered.error().reason)).c_str());
            } else {
                // Dense iron placed into the larger silicate volume relaxes cleanly to 0 Pa without vapor failure.
                requireSimulationCondition(
                    failures, recovered && recovered->pressurePascals == 0.0,
                    (inputs + (recovered ? " | relaxed cleanly to 0 Pa" : " | " + recovered.error().reason)).c_str());
            }
        }
        requireSimulationCondition(failures,
                                   before.field->fields->internalEnergyJoules ==
                                           std::vector{ironEnergy, silicateEnergy} &&
                                       world::pointComponents(*before.field->fields, 0)[0].kilograms == 1000 &&
                                       world::pointComponents(*before.field->fields, 1)[1].kilograms == 1000,
                                   "The original S01 energy and pure stocks survive candidate evaluation");
    }
}
} // namespace

int runMixingExchangeIntegrationTests() {
    int failures = 0;
    checkRecovery(failures);
    return failures;
}
} // namespace derivean::simulation::test
