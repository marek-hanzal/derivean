#pragma once

#include "planet/schema/PlanetState.hpp"
#include "world-balance/constant/Resolution.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <array>
#include <memory>

namespace derivean::application::test {

// Display fixture on the four reference layers. The first outer velocity has local east, north, up = (3, 4, 12) nm/s.
inline simulation::planet::PlanetState mantleMapFixture(simulation::planet::PlanetState planet, int sign) {
    using namespace simulation::planet;
    const auto& grid = *planet.grid;
    const std::size_t count = grid.totalCellCount;
    constexpr std::array radial{3., -6., 9., 12.};
    constexpr std::array joules{7, 2, -3, 0};
    constexpr auto countsPerJoule = world::QuantityCount{1} << world::internalEnergyFractionBits;
    const auto size = count * radial.size();
    auto flow = std::make_shared<MantleFlow>();
    auto motions = std::make_shared<std::vector<MantleMotion>>(size);
    flow->responses = std::make_shared<const std::vector<MantleResponse>>(size);
    flow->outwardHeatCounts.resize(size);
    for (std::size_t cell = 0; cell < count; ++cell) {
        // Change sign and magnitude across each panel. The two maps have different spatial patterns.
        const auto column = cell % grid.panelWidth;
        const auto row = cell / grid.panelWidth % grid.panelWidth;
        const auto magnitude = static_cast<int>(column + 1);
        const auto motionFactor = sign * (column < grid.panelWidth / 2 ? magnitude : -magnitude);
        const auto heatFactor = sign * (row < grid.panelWidth / 2 ? magnitude : -magnitude);
        const auto up = grid.cellDirections[cell];
        world::Vector3Double east, north;
        world::computeGeographicEastNorthTangents(up, east, north);
        const auto horizontal = world::addVectors(world::scaleVector(east, 3.), world::scaleVector(north, 4.));
        for (std::size_t layer = 0; layer < radial.size(); ++layer) {
            const auto index = layer * count + cell;
            const auto velocity = world::addVectors(horizontal, world::scaleVector(up, radial[layer]));
            (*motions)[index].velocityMetersPerSecond = world::scaleVector(velocity, motionFactor * 1.e-9);
            flow->outwardHeatCounts[index] = heatFactor * joules[layer] * countsPerJoule;
        }
    }
    // Same physical epoch as the end of generation. Only the local part distinguishes the two instants.
    flow->start = {144155116800000000., 0.125};
    flow->durationSeconds = .25;
    planet.clock = {flow->start.epochSeconds, .375};
    flow->motions = std::move(motions);
    auto materials = std::make_shared<PlanetMaterials>(*planet.materials);
    materials->mantleFlow = std::move(flow);
    planet.materials = std::move(materials);
    return planet;
}

} // namespace derivean::application::test
