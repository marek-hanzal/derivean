#include "layered-cooling-channel/fn/AdvanceLayeredChannel.hpp"

#include "conductive-layer-column/fn/AdvanceConductiveLayerColumn.hpp"
#include "free-surface-channel/fn/AdjustFreeSurfaceFaceMobility.hpp"
#include "free-surface-channel/fn/AdvanceFreeSurfaceChannel.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::simulation::layeredCoolingChannel {
namespace {

using namespace conductiveLayerColumn;

[[nodiscard]] std::vector<double> readLayerLiquidMasses(
    const LayeredCoolingChannelState& state, const ConductiveColumnProperties& properties) {
    std::vector<double> mobile;
    mobile.reserve(state.columns.size() * state.columns.front().size());
    for (const auto& column : state.columns) {
        for (const auto& layer : column) mobile.push_back(layerLiquidMassKilograms(layer, properties));
    }
    return mobile;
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
    std::span<const double> liquid, double transferMassFactor, std::span<double> shares) {
    const std::size_t count = shares.size();
    std::vector<double> outgoingFromLeftFace(count);
    double leftMass = columnMassKilograms(previous.columns.front());
    for (std::size_t face = 0; face < previous.faceDepthWeights.size(); ++face) {
        const double rightMass = columnMassKilograms(previous.columns[face + 1]);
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
            const double temperature = layerTemperatureKelvin(previous.columns[donor][layer], properties);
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

[[nodiscard]] bool updateFaceWeights(const ConductiveColumnProperties& properties, const LayeredCoolingChannelState& previous,
    LayeredCoolingChannelState& next, std::span<const double> previousLiquid, double faceMass, std::span<double> shares) {
    const auto liquid = readLayerLiquidMasses(next, properties);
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
            const double oldShared = sharedMobileFraction(previousLiquid, count, face,
                columnMassKilograms(previous.columns[face]), columnMassKilograms(previous.columns[face + 1]), shares);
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

std::optional<LayeredCoolingChannelState> advanceLayeredChannel(
    const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry, const ConductiveColumnProperties& properties,
    const LayeredCoolingChannelState& state, double stepSeconds) {
    if (state.columns.empty() || state.columns.front().empty() || state.faceDepthWeights.size() != state.columns.size() - 1 ||
        state.faceWeightedVelocitiesMetersPerSecond.size() != state.faceDepthWeights.size() ||
        !(state.radiatedJoules >= 0.0 && std::isfinite(state.radiatedJoules)) ||
        geometry.densityKilogramsPerCubicMeter != properties.densityKilogramsPerCubicMeter ||
        geometry.cellLengthMeters * geometry.widthMeters != properties.areaSquareMeters) return std::nullopt;
    const auto layerCount = state.columns.front().size();
    if (!std::ranges::all_of(state.columns, [layerCount](const auto& column) { return column.size() == layerCount; })) {
        return std::nullopt;
    }
    const double massPerMeter = properties.densityKilogramsPerCubicMeter * properties.areaSquareMeters;
    const auto surface = readLayeredChannelSurface(state, massPerMeter, geometry.referenceDepthMeters);
    auto advanced = freeSurfaceChannel::advanceFreeSurfaceChannel(geometry, surface, stepSeconds, state.faceDepthWeights);
    if (!advanced) return std::nullopt;
    auto next = state;
    next.faceWeightedVelocitiesMetersPerSecond = std::move(advanced->faceVelocitiesMetersPerSecond);
    const auto previousLiquid = readLayerLiquidMasses(state, properties);
    const double faceMass = massPerMeter * geometry.referenceDepthMeters;
    std::vector<double> shares(layerCount);
    if (!transferLiquid(properties, state, next, previousLiquid, faceMass * (stepSeconds / geometry.cellLengthMeters), shares)) {
        return std::nullopt;
    }
    for (auto& column : next.columns) {
        const auto emitted = advanceConductiveLayerColumn(column, properties, stepSeconds);
        if (!emitted) return std::nullopt;
        next.radiatedJoules += *emitted;
    }
    if (stepSeconds > 0.0 && !updateFaceWeights(properties, state, next, previousLiquid, faceMass, shares)) return std::nullopt;
    return std::isfinite(next.radiatedJoules) ? std::optional(std::move(next)) : std::nullopt;
}

} // namespace derivean::simulation::layeredCoolingChannel
