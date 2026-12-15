#pragma once
#include "hydrostatic-balance/fn/Balance.hpp"
#include "hydrostatic-graph/fn/VerifyProjection.hpp"
#include "hydrostatic-spatial/SpatialCase.hpp"

namespace derivean::simulation::test::hydrostaticSpatial {
inline hydrostatic::HydrostaticBalance assess(const SpatialCase& body, double limit) {
    auto result = hydrostatic::assessHydrostaticBalance(body.matter->fields, body.layerByPoint,
                                                        recoveredPressures(body.recovered), limit);
    if (!result) {
        throw std::runtime_error(body.name + " " + result.error().reason);
    }
    if (!result->mechanics.field || result->mechanics.field->fields != body.matter->fields ||
        result->mechanics.volumes.size() != body.recovered.size() ||
        result->pressureForcesNewtons.size() != body.recovered.size()) {
        throw std::runtime_error(body.name + " forces must belong to each point of the recovered inventory");
    }
    return std::move(*result);
}

// Every column joins the two frusta on opposite sides of the selected mass boundary. Their shared
// face is internal to the six-tetrahedron control volume. A sum over the whole sphere would vanish by symmetry.
inline std::pair<double, world::Vector3Double> checkForces(int& failures, const SpatialCase& body,
                                                           const hydrostatic::HydrostaticBalance& balance,
                                                           std::size_t faces, double limit) {
    const auto& mechanics = balance.mechanics;
    const auto& diagnostics = balance.diagnostics;
    const auto& name = body.name;
    requireSimulationNear(failures, (name + " equivalent radius").c_str(), diagnostics.equivalentRadiusMeters,
                          body.radial.radiusMeters, 1e-7, "m");
    // Equivalent-sphere binding energy includes sphere self-energy (~4.3% deeper on 20-face coarse mesh, shrinking with
    // N).
    requireSimulationNear(failures, (name + " binding energy").c_str(), mechanics.potentialEnergyJoules,
                          body.radial.gravitationalEnergyJoules,
                          (faces == 20 ? 0.05 : 0.02) * std::abs(body.radial.gravitationalEnergyJoules), "J");
    double largest = 0;
    for (std::size_t point = 0; point < mechanics.volumes.size(); ++point) {
        const auto& volume = mechanics.volumes[point];
        const auto pressure = balance.pressureForcesNewtons[point];
        const auto weight = volume.forceNewtons;
        const double residual = computeVectorLength(addVectors(weight, pressure)) / computeVectorLength(weight);
        const auto label = std::format("{} tetrahedron {}", name, point);
        requireSimulationNear(failures, label.c_str(), residual, 0, limit, "relative force");
        requireSimulationCondition(failures,
                                   computeDotProduct(weight, volume.centroidMeters) < 0 &&
                                       computeDotProduct(pressure, volume.centroidMeters) > 0,
                                   (label + " inward gravity and outward pressure force").c_str());
        largest = std::max(largest, residual);
    }
    requireSimulationNear(failures, (name + " maximum residual").c_str(), diagnostics.maximumRelativeForceResidual,
                          largest, 1e-14, "relative force");
    double worstColumn = 0;
    world::Vector3Double firstWeight{};
    const auto middle = body.radial.shells.size() / 2;
    for (std::size_t face = 0; face < faces; ++face) {
        world::Vector3Double weight{}, pressure{};
        for (auto layer : {middle - 1, middle}) {
            const auto first = faces * (1 + 3 * (layer - 1)) + face * 3;
            for (std::size_t point = first; point < first + 3; ++point) {
                weight = addVectors(weight, mechanics.volumes.at(point).forceNewtons);
                pressure = addVectors(pressure, balance.pressureForcesNewtons.at(point));
            }
        }
        const auto label = std::format("{} column {}", name, face);
        const double residual = computeVectorLength(addVectors(weight, pressure)) / computeVectorLength(weight);
        requireSimulationNear(failures, label.c_str(), residual, 0, limit / 2, "relative force");
        gravitySpheres::checkDirection(failures, label, pressure, scaleVector(weight, -1), std::asin(limit / 2));
        worstColumn = std::max(worstColumn, residual);
        if (face == 0) {
            firstWeight = weight;
        }
    }
    return {worstColumn, firstWeight};
}

inline void rejectLocalHeating(int& failures, const SpatialCase& body, const hydrostatic::RadialInput& input) {
    // Impose a known external heat input on a separate copy. Only S04 can set the new pressure.
    constexpr std::uint32_t point = 100;
    auto changed = std::make_shared<world::MaterialFields>(*body.matter->fields);
    changed->internalEnergyJoules.at(point) += 25'000 * world::pointProperties(*changed, point).massKilograms;
    const auto states = recover(*changed);
    requireSimulationCondition(failures,
                               states.at(point).temperatureKelvin > body.recovered.at(point).temperatureKelvin &&
                                   states.at(point).pressurePascals > body.recovered.at(point).pressurePascals,
                               "Fe 1500 K, point 100 +25 kJ/kg at constant volume raises temperature and pressure");
    const auto projection =
        hydrostatic::binding::verifyProjection(*changed, states, body.layerByPoint, input, body.radial);
    requireSimulationCondition(failures, !projection, "Original radial inventory rejects the extra 25 kJ/kg");
    const double limit = hydrostatic::coarseForceResidualLimit(0);
    const auto balance =
        hydrostatic::assessHydrostaticBalance(changed, body.layerByPoint, recoveredPressures(states), limit);
    requireSimulationCondition(failures,
                               !balance && balance.error().point && balance.error().diagnostics &&
                                   balance.error().diagnostics->maximumRelativeForceResidual > limit &&
                                   balance.error().point == balance.error().diagnostics->worstPoint,
                               "Fe 1500 K, point 100 +25 kJ/kg fails the local force limit");
    if (currentTest.verbose && !balance) {
        std::printf("Heated point %u, %.12g K, %.12g Pa, %s\n", point, states.at(point).temperatureKelvin,
                    states.at(point).pressurePascals, balance.error().reason.c_str());
    }
}
} // namespace derivean::simulation::test::hydrostaticSpatial
