#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "plate-probe/fn/DescribePlateMarkers.hpp"
#include "plate-survey/schema/PlateSurvey.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdint>
#include <optional>
#include <utility>

namespace derivean::simulation::planet {

[[nodiscard]] inline bool finitePlateVector(world::Vector3Double value) {
    return std::isfinite(value.coordinateX) && std::isfinite(value.coordinateY) && std::isfinite(value.coordinateZ);
}

[[nodiscard]] inline nlohmann::json describePlateLayer(const PlateLayerMotion& layer, std::size_t index) {
    const auto velocity = layer.tangentVelocityMetersPerSecond;
    const auto speed = std::hypot(velocity.coordinateX, velocity.coordinateY, velocity.coordinateZ);
    const auto rotation = layer.angularVelocityRadiansPerSecond;
    if (!(layer.radiusMeters > 0.) || !std::isfinite(layer.radiusMeters) || !std::isfinite(speed) ||
        !finitePlateVector(rotation) || !std::isfinite(layer.outwardVelocityMetersPerSecond) ||
        !std::isfinite(layer.strainRatePerSecond)) {
        return nullptr;
    }
    nlohmann::json direction = nullptr;
    if (speed > 0.) {
        direction = {velocity.coordinateX / speed, velocity.coordinateY / speed, velocity.coordinateZ / speed};
    }
    return {{"silicateLayer", index},
            {"radiusMeters", layer.radiusMeters},
            {"tangentVelocityMetersPerSecond", describeCoordinates(velocity)},
            {"tangentSpeedMetersPerSecond", speed},
            {"tangentDirectionUnit", std::move(direction)},
            {"angularVelocityRadiansPerSecond", describeCoordinates(rotation)},
            {"outwardVelocityMetersPerSecond", layer.outwardVelocityMetersPerSecond},
            {"strainRatePerSecond", layer.strainRatePerSecond}};
}

// Keep the same orientation even when probing the second cell. The signed
// projections come from the contact measurement before velocity rounding.
[[nodiscard]] inline nlohmann::json describePlateInterfaces(const PlateSurvey& survey, std::uint32_t cellIndex,
                                                            double radiusMeters) {
    const auto count = survey.columns.size();
    if (cellIndex >= count) {
        return nullptr;
    }
    const auto& indices = survey.columns[cellIndex].interfaces;
    nlohmann::json::array_t interfaces(indices.size());
    for (const auto index : indices) {
        if (index >= survey.interfaces.size()) {
            return nullptr;
        }
        const auto& [edge, geometry, motion] = survey.interfaces[index];
        if (edge.first >= count || edge.second >= count || edge.first == edge.second ||
            (edge.first != cellIndex && edge.second != cellIndex) || edge.firstSide >= interfaces.size() ||
            edge.secondSide >= interfaces.size()) {
            return nullptr;
        }
        const auto side = cellIndex == edge.first ? edge.firstSide : edge.secondSide;
        const auto firstRegion = survey.columns[edge.first].region;
        const auto secondRegion = survey.columns[edge.second].region;
        const auto point = world::scaleVector(geometry.up, radiusMeters);
        if (!interfaces[side].is_null() || (firstRegion && *firstRegion >= count) ||
            (secondRegion && *secondRegion >= count) || !finitePlateVector(point) ||
            !finitePlateVector(geometry.normal) || !finitePlateVector(geometry.strike) ||
            !(geometry.lengthMeters > 0.) || !std::isfinite(geometry.lengthMeters) ||
            !(geometry.separationMeters > 0.) || !std::isfinite(geometry.separationMeters) ||
            !finitePlateVector(motion.firstVelocityMetersPerSecond) ||
            !finitePlateVector(motion.secondVelocityMetersPerSecond) ||
            !std::isfinite(motion.separationMetersPerSecond) || !std::isfinite(motion.slidingMetersPerSecond)) {
            return nullptr;
        }
        interfaces[side] = {
            {"interfaceIndex", index},
            {"firstCellIndex", edge.first},
            {"secondCellIndex", edge.second},
            {"firstSide", edge.firstSide},
            {"secondSide", edge.secondSide},
            {"firstRegion", firstRegion},
            {"secondRegion", secondRegion},
            {"pointMeters", describeCoordinates(point)},
            {"upUnit", describeCoordinates(geometry.up)},
            {"normalUnit", describeCoordinates(geometry.normal)},
            {"strikeUnit", describeCoordinates(geometry.strike)},
            {"lengthMeters", geometry.lengthMeters},
            {"separationMeters", geometry.separationMeters},
            {"firstVelocityMetersPerSecond", describeCoordinates(motion.firstVelocityMetersPerSecond)},
            {"secondVelocityMetersPerSecond", describeCoordinates(motion.secondVelocityMetersPerSecond)},
            {"separationMetersPerSecond", motion.separationMetersPerSecond},
            {"slidingMetersPerSecond", motion.slidingMetersPerSecond}};
    }
    return interfaces;
}

[[nodiscard]] inline nlohmann::json describePlates(const MantleFlow& flow, const world::WorldGrid& grid,
                                                   std::uint32_t cellIndex, std::optional<std::size_t> silicateLayer) {
    const std::size_t count = grid.totalCellCount;
    if (!flow.plateSurvey || cellIndex >= count || grid.sphericalRadiiMeters.size() < 3 ||
        !time::isFiniteSimulationClock(flow.start) || !(flow.durationSeconds > 0.) ||
        !std::isfinite(flow.durationSeconds)) {
        return nullptr;
    }
    const auto& survey = *flow.plateSurvey;
    const auto layers = grid.sphericalRadiiMeters.size() - 2;
    if (survey.columns.size() != count || survey.interfaces.size() != 2 * count ||
        survey.layers.size() != layers * count || (silicateLayer && *silicateLayer >= layers)) {
        return nullptr;
    }
    const auto& column = survey.columns[cellIndex];
    const auto motion = [&](std::size_t layer) {
        return describePlateLayer(survey.layers[layer * count + cellIndex], layer);
    };
    auto surface = motion(layers - 1);
    auto layer = silicateLayer ? motion(*silicateLayer) : nlohmann::json(nullptr);
    auto interfaces = describePlateInterfaces(survey, cellIndex, grid.planetRadiusMeters);
    auto markers = describePlateMarkers(flow, grid, cellIndex);
    if (markers.is_null() || surface.is_null() || (silicateLayer && layer.is_null()) || interfaces.is_null() ||
        !std::isfinite(column.connectedFraction) || !std::isfinite(column.fracturedThicknessFraction) ||
        !std::isfinite(column.stressPascals)) {
        return nullptr;
    }
    return {{"start", {{"epochSeconds", flow.start.epochSeconds}, {"localSeconds", flow.start.localSeconds}}},
            {"durationSeconds", flow.durationSeconds},
            {"cellIndex", cellIndex},
            {"region", column.region},
            {"connectedFraction", column.connectedFraction},
            {"fracturedThicknessFraction", column.fracturedThicknessFraction},
            {"stressPascals", column.stressPascals},
            {"surface", std::move(surface)},
            {"layer", std::move(layer)},
            {"relativeVelocityConvention", "secondMinusFirst"},
            {"interfaces", std::move(interfaces)},
            {"markers", std::move(markers)}};
}

} // namespace derivean::simulation::planet
