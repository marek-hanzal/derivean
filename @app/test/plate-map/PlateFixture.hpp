#pragma once

#include "SupportMapFixture.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "plate-contact/fn/PlateContact.hpp"
#include "plate-survey/schema/PlateSurvey.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::application::test {

// The ten-wide +X panel shares its upper row with the right column of +Z.
// Give each of its four sides a different relative motion at the same point.
inline constexpr std::size_t samplePlateCell = 95;
inline constexpr double testPlateSpeed = 1.e-9;

inline simulation::planet::PlanetState plateFixture() {
    using namespace simulation::planet;
    auto planet = smallMapFixture().value();
    auto materials = std::make_shared<PlanetMaterials>(*planet.materials);
    const auto& grid = *planet.grid;
    materials->network = buildMantleNetwork(grid, *materials->hydrostaticProfile);
    const auto& network = *materials->network;
    const auto count = grid.totalCellCount;
    auto flow = std::make_shared<MantleFlow>();
    flow->durationSeconds = 16.;
    planet.clock = simulation::time::advanceSimulationClock({}, flow->durationSeconds);
    flow->motions = std::make_shared<const std::vector<MantleMotion>>(4 * count);
    flow->responses = std::make_shared<const std::vector<MantleResponse>>(4 * count);
    flow->outwardHeatCounts.resize(4 * count);

    auto survey = std::make_shared<PlateSurvey>();
    survey->columns.resize(count);
    survey->layers.resize(4 * count);
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        auto& column = survey->columns[cell];
        if (cell / 100 != 1) {
            column.region = cell / 100 * 100;
        }
        column.interfaces = network.edgeBySide[cell];
        world::Vector3Double east, north;
        world::computeGeographicEastNorthTangents(grid.cellDirections[cell], east, north);
        for (std::size_t layer = 0; layer < 4; ++layer) {
            auto& motion = survey->layers[layer * count + cell];
            motion.radiusMeters =
                layer == 3 ? grid.planetRadiusMeters
                           : std::midpoint(grid.sphericalRadiiMeters[layer], grid.sphericalRadiiMeters[layer + 1]);
            motion.tangentVelocityMetersPerSecond =
                layer == 3 ? scaleVector(east, testPlateSpeed) : scaleVector(north, (4 - layer) * testPlateSpeed);
            motion.outwardVelocityMetersPerSecond = (static_cast<double>(layer) - 2.) * testPlateSpeed;
        }
    }
    for (const auto& edge : network.edges) {
        const auto geometry = plateContactGeometry(grid, edge).value();
        PlateContactMotion motion{};
        if (edge.first / 100 != edge.second / 100) {
            const double separation = edge.second / 100 == 4 ? 2. : edge.second / 100 == 5 ? -3. : 0.;
            const double slip = edge.second / 100 == 2 ? -5. : edge.second / 100 == 3 ? 0. : -1.;
            motion.firstVelocityMetersPerSecond = scaleVector(geometry.normal, testPlateSpeed);
            motion.secondVelocityMetersPerSecond =
                addVectors(scaleVector(geometry.normal, (1. + separation) * testPlateSpeed),
                           scaleVector(geometry.strike, slip * testPlateSpeed));
            motion.separationMetersPerSecond = separation * testPlateSpeed;
            motion.slidingMetersPerSecond = slip * testPlateSpeed;
        }
        survey->interfaces.push_back({edge, geometry, motion});
    }
    const auto adjacent = network.edges.at(network.edgeBySide[samplePlateCell][3]).second;
    auto opening = std::make_shared<FaultState>();
    opening->markers.resize(count);
    opening->markers[7] = {.direction = grid.cellDirections[samplePlateCell], .lengthMeters = 1.};
    auto final = std::make_shared<FaultState>(*opening);
    final->markers[7].direction = grid.cellDirections[adjacent];
    final->markers[9] = {.direction = grid.cellDirections[adjacent], .lengthMeters = 1.};
    survey->markerIndices = {7, 9};
    survey->markerOffsets.resize(count + 1);
    std::fill(survey->markerOffsets.begin() + adjacent + 1, survey->markerOffsets.end(), 2U);
    flow->openingFaults = opening;
    flow->faults = final;
    flow->plateSurvey = survey;
    materials->mantleFlow = flow;
    planet.materials = materials;
    return planet;
}

} // namespace derivean::application::test
