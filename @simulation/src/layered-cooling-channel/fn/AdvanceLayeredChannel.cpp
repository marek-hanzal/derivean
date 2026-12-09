#include "layered-cooling-channel/fn/AdvanceLayeredChannel.hpp"

#include "conductive-layer-column/fn/AdvanceConductiveLayerColumn.hpp"
#include "free-surface-channel/fn/AdjustFreeSurfaceFaceMobility.hpp"
#include "free-surface-channel/fn/AdvanceFreeSurfaceChannel.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::layeredCoolingChannel {
namespace {

using namespace conductiveLayerColumn;

void readLayerLiquidMasses(const LayeredCoolingChannelState& state, const ConductiveColumnProperties& properties,
    std::vector<double>& mobile) {
    mobile.clear();
    mobile.reserve(state.columns.size() * state.columns.front().size());
    for (const auto& column : state.columns) {
        for (const auto& layer : column) mobile.push_back(layerLiquidMassKilograms(layer, properties));
    }
}

void readPreviousLayers(const LayeredCoolingChannelState& state, const ConductiveColumnProperties& properties,
    double massPerMeter, double referenceDepthMeters, LayeredCoolingChannelWorkspace& workspace) {
    const std::size_t layerCount = state.columns.size() * state.columns.front().size();
    workspace.previousTemperatures.resize(layerCount);
    workspace.previousLiquidMasses.resize(layerCount);
    workspace.previousColumnMasses.resize(state.columns.size());
    workspace.surface.cellSurfaceOffsetsMeters.resize(state.columns.size());
    workspace.surface.faceVelocitiesMetersPerSecond = state.faceWeightedVelocitiesMetersPerSecond;
    std::size_t layerIndex = 0;
    for (std::size_t columnIndex = 0; columnIndex < state.columns.size(); ++columnIndex) {
        double mass = 0.0;
        for (const auto& layer : state.columns[columnIndex]) {
            const double temperature = layerTemperatureKelvin(layer, properties);
            workspace.previousTemperatures[layerIndex] = temperature;
            workspace.previousLiquidMasses[layerIndex] =
                layer.massKilograms * phaseChange::computeMeltFraction(temperature, properties.material.phase);
            ++layerIndex;
            mass += layer.massKilograms;
        }
        workspace.previousColumnMasses[columnIndex] = mass;
        workspace.surface.cellSurfaceOffsetsMeters[columnIndex] = mass / massPerMeter - referenceDepthMeters;
    }
}

[[nodiscard]] double sharedMobileFraction(std::span<const double> liquid, std::size_t layerCount, std::size_t face,
    double leftMass, double rightMass, std::span<double> shares) noexcept {
    const std::size_t leftStart = face * layerCount;
    const std::size_t rightStart = leftStart + layerCount;
    double sum = 0.0;
    for (std::size_t layer = 0; layer < layerCount; ++layer) {
        shares[layer] = std::min(liquid[leftStart + layer] / leftMass, liquid[rightStart + layer] / rightMass);
        sum += shares[layer];
    }
    return sum;
}

[[nodiscard]] bool transferLiquid(
    const ConductiveColumnProperties& properties, const LayeredCoolingChannelState& previous, LayeredCoolingChannelState& next,
    double transferMassFactor, LayeredCoolingChannelWorkspace& workspace) {
    auto& shares = workspace.shares;
    const auto liquid = std::span<const double>{workspace.previousLiquidMasses};
    const std::size_t count = shares.size();
    auto& outgoingFromLeftFace = workspace.outgoingFromLeftFace;
    outgoingFromLeftFace.assign(count, 0.0);
    double leftMass = workspace.previousColumnMasses.front();
    for (std::size_t face = 0; face < previous.faceDepthWeights.size(); ++face) {
        const double rightMass = workspace.previousColumnMasses[face + 1];
        const double midpointVelocity = std::midpoint(previous.faceWeightedVelocitiesMetersPerSecond[face],
            next.faceWeightedVelocitiesMetersPerSecond[face]);
        const double transfer = transferMassFactor * previous.faceDepthWeights[face] * midpointVelocity;
        const double sharedFraction = transfer == 0.0 ? 0.0 : sharedMobileFraction(liquid, count, face, leftMass, rightMass, shares);
        if (transfer != 0.0 && !(sharedFraction > 0.0)) return false;
        for (std::size_t layer = 0; layer < count; ++layer) {
            const double moved = transfer == 0.0 ? 0.0 : transfer * (shares[layer] / sharedFraction);
            const std::size_t index = face * count + layer;
            const double outgoing = outgoingFromLeftFace[layer] + std::max(0.0, moved);
            if (!(outgoing <= liquid[index])) return false;
            outgoingFromLeftFace[layer] = std::max(0.0, -moved);
            if (moved == 0.0) continue;
            const std::size_t donor = moved > 0.0 ? face : face + 1;
            const double temperature = workspace.previousTemperatures[donor * count + layer];
            const double enthalpy = moved * coolingChannel::specificLiquidEnthalpy(temperature, properties.material);
            auto& left = next.columns[face][layer];
            auto& right = next.columns[face + 1][layer];
            left.massKilograms -= moved;
            right.massKilograms += moved;
            left.enthalpyJoules -= enthalpy;
            right.enthalpyJoules += enthalpy;
        }
        leftMass = rightMass;
    }
    const auto lastColumn = liquid.last(count);
    for (std::size_t layer = 0; layer < count; ++layer) {
        if (!(outgoingFromLeftFace[layer] <= lastColumn[layer])) return false;
    }
    return true;
}

[[nodiscard]] bool updateFaceWeights(const ConductiveColumnProperties& properties,
    LayeredCoolingChannelState& next, double faceMass, LayeredCoolingChannelWorkspace& workspace) {
    // All face weights read the same post-conduction state before frictional heating.
    readLayerLiquidMasses(next, properties, workspace.cooledLiquidMasses);
    const auto& liquid = workspace.cooledLiquidMasses;
    auto& shares = workspace.shares;
    const std::size_t count = shares.size();
    double leftMass = columnMassKilograms(next.columns.front());
    for (std::size_t face = 0; face < next.faceDepthWeights.size(); ++face) {
        const double rightMass = columnMassKilograms(next.columns[face + 1]);
        const double fraction = sharedMobileFraction(liquid, count, face, leftMass, rightMass, shares);
        if (!(fraction >= 0.0 && fraction <= 1.0 + 1.0e-12)) return false;
        const double newWeight = std::sqrt(std::min(1.0, fraction));
        const double heatPerNeighbor = 0.5 * freeSurfaceChannel::adjustFreeSurfaceFaceMobility(
            next.faceDepthWeights[face], newWeight, faceMass, next.faceWeightedVelocitiesMetersPerSecond[face]);
        if (!std::isfinite(heatPerNeighbor)) return false;
        if (heatPerNeighbor > 0.0) {
            // Return lost kinetic energy to the old liquid that carried momentum.
            const double oldShared = sharedMobileFraction(workspace.previousLiquidMasses, count, face,
                workspace.previousColumnMasses[face], workspace.previousColumnMasses[face + 1], shares);
            if (!(oldShared > 0.0)) return false;
            for (std::size_t layer = 0; layer < count; ++layer) {
                const double heating = heatPerNeighbor * (shares[layer] / oldShared);
                next.columns[face][layer].enthalpyJoules += heating;
                next.columns[face + 1][layer].enthalpyJoules += heating;
                if (!std::isfinite(next.columns[face][layer].enthalpyJoules) ||
                    !std::isfinite(next.columns[face + 1][layer].enthalpyJoules)) return false;
            }
        }
        next.faceDepthWeights[face] = newWeight;
        leftMass = rightMass;
    }
    return true;
}

} // namespace

bool advanceLayeredChannel(
    const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry, const ConductiveColumnProperties& properties,
    const LayeredCoolingChannelState& state, double stepSeconds,
    LayeredCoolingChannelState& trial, LayeredCoolingChannelWorkspace& workspace) {
    if (&state == &trial || state.columns.empty() || state.columns.front().empty() || state.faceDepthWeights.size() != state.columns.size() - 1 ||
        state.faceWeightedVelocitiesMetersPerSecond.size() != state.faceDepthWeights.size() ||
        !(state.radiatedJoules >= 0.0 && std::isfinite(state.radiatedJoules)) ||
        geometry.densityKilogramsPerCubicMeter != properties.densityKilogramsPerCubicMeter ||
        geometry.cellLengthMeters * geometry.widthMeters != properties.areaSquareMeters) return false;
    const auto layerCount = state.columns.front().size();
    if (!std::ranges::all_of(state.columns, [layerCount](const auto& column) { return column.size() == layerCount; })) {
        return false;
    }
    const double massPerMeter = properties.densityKilogramsPerCubicMeter * properties.areaSquareMeters;
    readPreviousLayers(state, properties, massPerMeter, geometry.referenceDepthMeters, workspace);
    if (!freeSurfaceChannel::advanceFreeSurfaceChannel(geometry, workspace.surface, stepSeconds, state.faceDepthWeights,
            workspace.advancedSurface, workspace.surfaceWorkspace)) return false;
    trial = state;
    trial.faceWeightedVelocitiesMetersPerSecond = workspace.advancedSurface.faceVelocitiesMetersPerSecond;
    const double faceMass = massPerMeter * geometry.referenceDepthMeters;
    workspace.shares.resize(layerCount);
    if (!transferLiquid(properties, state, trial, faceMass * (stepSeconds / geometry.cellLengthMeters), workspace)) return false;
    for (auto& column : trial.columns) {
        const auto emitted = advanceConductiveLayerColumn(column, properties, stepSeconds);
        if (!emitted) return false;
        trial.radiatedJoules += *emitted;
    }
    if (stepSeconds > 0.0 && !updateFaceWeights(properties, trial, faceMass, workspace)) return false;
    return std::isfinite(trial.radiatedJoules);
}

} // namespace derivean::simulation::layeredCoolingChannel
