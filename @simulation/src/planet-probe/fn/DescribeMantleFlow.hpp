#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "relief-profile/fn/ReliefTransfers.hpp"
#include "world-grid/fn/Panel.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeMantleFlow(const MantleFlow& flow, const MantleNetwork& network,
                                                       const world::WorldGrid& grid,
                                                       const world::VolumeAddress& address) {
    const auto [column, row, plane] = address.root;
    if (grid.sphericalRadiiMeters.size() < 4 || plane < grid.transitionIntervals ||
        grid.cellDirections.size() != grid.totalCellCount) {
        return nullptr;
    }
    const auto cell = world::surfaceIndex(grid.panelWidth, address.block, column, row);
    const auto width = grid.totalCellCount;
    const auto layer = plane - grid.transitionIntervals;
    const auto edges = network.edges.size();
    const auto layers = grid.sphericalRadiiMeters.size() - 2;
    const auto radialStart = layers * edges;
    const auto relief = reliefTransfers(network, flow, width, cell);
    if (!relief || layer >= layers || !flow.responses || !flow.motions || flow.responses->size() != layers * width ||
        flow.motions->size() != layers * width || flow.outwardHeatCounts.size() != layers * width ||
        network.faces.size() != radialStart + (layers - 1) * width || flow.transfers.size() != network.faces.size()) {
        return nullptr;
    }
    const auto index = layer * width + cell;
    const auto& response = flow.responses->at(index);
    const auto& motion = flow.motions->at(index);
    const auto& velocity = motion.velocityMetersPerSecond;
    const auto upward = flow.outwardHeatCounts.at(index);
    const auto received = index >= grid.totalCellCount ? flow.outwardHeatCounts.at(index - grid.totalCellCount) : 0;
    world::QuantityCount gain{};
    if (__builtin_sub_overflow(received, upward, &gain)) {
        return nullptr;
    }
    std::array<double, 6> outwardMass{};
    std::array<std::string, 6> transferredMass{};
    std::array<std::string, 6> transferredEnergy{};
    std::array<std::string, 4> transferredSurface{};
    std::array<std::string, 4> transferredBasal{};
    std::array<std::string, 4> transferredSheet{};
    auto neighbors = nlohmann::json::array();
    world::QuantityCount massGain{};
    world::QuantityCount energyGain{};
    for (unsigned side = 0; side < 6; ++side) {
        world::MaterialBalance outward{};
        std::optional<std::size_t> face;
        if (side < 4) {
            const auto edge = network.edgeBySide.at(cell)[side];
            face = layer * edges + edge;
            transferredSheet[side] = world::encodeCount(layer + 1 == layers ? relief->outwardSheetMassCounts[side] : 0);
            transferredSurface[side] =
                world::encodeCount(layer + 1 == layers ? relief->outwardSurfaceMassCounts[side] : 0);
            transferredBasal[side] = world::encodeCount(layer + 2 == layers ? relief->outwardBasalMassCounts[side] : 0);
        } else if (side == 4 && layer > 0) {
            face = radialStart + index - width;
        } else if (side == 5 && layer + 1 < layers) {
            face = radialStart + index;
        }
        if (face) {
            const auto [first, second] = network.faces.at(*face);
            const auto adjacent = first == index ? second : first;
            neighbors.push_back({{"cellIndex", adjacent % width}, {"silicateLayer", adjacent / width}});
            outward = flow.transfers.at(*face);
            if (first != index &&
                (second != index || __builtin_sub_overflow(world::QuantityCount{}, outward.mass, &outward.mass) ||
                 __builtin_sub_overflow(world::QuantityCount{}, outward.internalEnergy, &outward.internalEnergy))) {
                return nullptr;
            }
        } else {
            neighbors.push_back(nullptr);
        }
        outwardMass[side] = world::massKilograms(outward);
        transferredMass[side] = world::encodeCount(outward.mass);
        transferredEnergy[side] = world::encodeCount(outward.internalEnergy);
        if (__builtin_sub_overflow(massGain, outward.mass, &massGain) ||
            __builtin_sub_overflow(energyGain, outward.internalEnergy, &energyGain)) {
            return nullptr;
        }
    }
    return {{"start", {{"epochSeconds", flow.start.epochSeconds}, {"localSeconds", flow.start.localSeconds}}},
            {"durationSeconds", flow.durationSeconds},
            {"densityKilogramsPerCubicMeter", response.densityKilogramsPerCubicMeter},
            {"buoyancyMetersPerSecondSquared", response.buoyancyMetersPerSecondSquared},
            {"dynamicViscosityPascalSeconds", response.dynamicViscosityPascalSeconds},
            {"expansivityPerKelvin", response.expansivityPerKelvin},
            {"velocityMetersPerSecond", describeCoordinates(velocity)},
            {"speedMetersPerSecond", std::hypot(velocity.coordinateX, velocity.coordinateY, velocity.coordinateZ)},
            {"radialMetersPerSecond", world::computeDotProduct(velocity, grid.cellDirections.at(cell))},
            {"outwardVolumeRateCubicMetersPerSecond", motion.outwardVolumeRateCubicMetersPerSecond},
            {"resolvedTransportApplied", true},
            {"cellIndex", cell},
            {"silicateLayer", layer},
            {"openingHeightMeters", flow.openingHeightsMeters.at(cell)},
            {"openingBasalDisplacementMeters", flow.openingBasalDisplacementsMeters.at(cell)},
            {"faceNeighbors", std::move(neighbors)},
            {"massFractionBits", world::massFractionBits},
            {"outwardMassKilograms", outwardMass},
            {"outwardMassCounts", transferredMass},
            {"outwardSurfaceMassCounts", transferredSurface},
            {"outwardSheetMassCounts", transferredSheet},
            {"outwardBasalMassCounts", transferredBasal},
            {"outwardAdvectedEnergyCounts", transferredEnergy},
            {"massGainCounts", world::encodeCount(massGain)},
            {"massGainKilograms", world::massKilograms({.mass = massGain})},
            {"advectedEnergyGainCounts", world::encodeCount(energyGain)},
            {"upperMixingHeatJoules", world::internalEnergyJoules({.internalEnergy = upward})},
            {"mixingHeatGainJoules", world::internalEnergyJoules({.internalEnergy = gain})},
            {"upperMixingHeatCounts", world::encodeCount(upward)},
            {"mixingHeatGainCounts", world::encodeCount(gain)},
            {"fractionBits", world::internalEnergyFractionBits}};
}

} // namespace derivean::simulation::planet
