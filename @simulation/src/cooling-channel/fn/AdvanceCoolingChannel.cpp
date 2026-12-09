#include "cooling-channel/fn/AdvanceCoolingChannel.hpp"

#include "cooling-channel/fn/CoolingChannelMass.hpp"
#include "cooling-channel/fn/ReadCoolingChannelCell.hpp"
#include "free-surface-channel/fn/AdvanceFreeSurfaceChannel.hpp"
#include "material/fn/BlackbodyRadiation.hpp"

#include <cmath>
#include <utility>

namespace derivean::simulation::coolingChannel {
namespace {

[[nodiscard]] double minimumEnthalpyJoules(const CoolingChannelMaterial& material, double massKilograms) noexcept {
    return -massKilograms * material.specificHeatCapacityJoulesPerKilogramKelvin * material.phase.solidusKelvin;
}

[[nodiscard]] bool validEnthalpy(double enthalpyJoules, double minimumJoules) noexcept {
    return std::isfinite(enthalpyJoules) && std::isfinite(minimumJoules) && enthalpyJoules >= minimumJoules;
}

[[nodiscard]] bool adjustMobileDepth(CoolingChannelState& state, std::size_t face, double newWeight,
    double referenceFaceMass) noexcept {
    const double oldWeight = state.faceDepthWeights[face];
    if (!std::isfinite(newWeight)) return false;
    if (oldWeight == newWeight) return true;
    auto& weightedVelocity = state.channel.faceVelocitiesMetersPerSecond[face];
    // Freezing removes moving mass. Melting adds mass at rest, which dilutes momentum.
    const double ratio = newWeight < oldWeight ? newWeight / oldWeight : oldWeight / newWeight;
    const double heatPerNeighbor = 0.25 * referenceFaceMass * weightedVelocity * weightedVelocity *
        (1.0 - ratio) * (1.0 + ratio);
    state.cellEnthalpiesJoules[face] += heatPerNeighbor;
    state.cellEnthalpiesJoules[face + 1] += heatPerNeighbor;
    weightedVelocity *= ratio;
    state.faceDepthWeights[face] = newWeight;
    return std::isfinite(state.cellEnthalpiesJoules[face]) && std::isfinite(state.cellEnthalpiesJoules[face + 1]);
}

[[nodiscard]] bool transferLiquidEnthalpy(const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry,
    const CoolingChannelMaterial& material, const CoolingChannelState& previous, CoolingChannelState& next,
    double stepSeconds) noexcept {
    const double massPerMeter = columnMassPerMeter(geometry);
    const double transportMassFactor = massPerMeter * geometry.referenceDepthMeters * (stepSeconds / geometry.cellLengthMeters);
    double outgoingFromLeftFace = 0.0;
    const auto availableLiquid = [&](std::size_t cell, double outgoingMass) {
        if (outgoingMass == 0.0) return true;
        const double temperature = readCoolingChannelCellTemperatureKelvin(geometry, material, previous, cell);
        return outgoingMass <= readCoolingChannelCellMassKilograms(geometry, previous, cell) *
            phaseChange::computeMeltFraction(temperature, material.phase);
    };
    for (std::size_t face = 0; face < previous.faceDepthWeights.size(); ++face) {
        const double midpointVelocity = 0.5 * (previous.channel.faceVelocitiesMetersPerSecond[face] +
            next.channel.faceVelocitiesMetersPerSecond[face]);
        const double transferredMass = transportMassFactor * previous.faceDepthWeights[face] * midpointVelocity;
        if (!availableLiquid(face, outgoingFromLeftFace + std::max(0.0, transferredMass))) return false;
        outgoingFromLeftFace = std::max(0.0, -transferredMass);
        if (transferredMass == 0.0) continue;
        const std::size_t donor = transferredMass > 0.0 ? face : face + 1;
        const double donorTemperature = readCoolingChannelCellTemperatureKelvin(geometry, material, previous, donor);
        const double transferredEnthalpy = transferredMass * specificLiquidEnthalpy(donorTemperature, material);
        next.cellEnthalpiesJoules[face] -= transferredEnthalpy;
        next.cellEnthalpiesJoules[face + 1] += transferredEnthalpy;
    }
    return availableLiquid(previous.cellEnthalpiesJoules.size() - 1, outgoingFromLeftFace);
}

[[nodiscard]] bool coolAndUpdateMobileDepth(const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry,
    const CoolingChannelMaterial& material, CoolingChannelState& state, double stepSeconds) noexcept {
    const double massPerMeter = columnMassPerMeter(geometry);
    const double area = geometry.cellLengthMeters * geometry.widthMeters;
    bool finite = true;
    const auto coolCell = [&](std::size_t cell) {
        const double mass = massPerMeter * (geometry.referenceDepthMeters + state.channel.cellSurfaceOffsetsMeters[cell]);
        auto& enthalpy = state.cellEnthalpiesJoules[cell];
        const double temperature = temperatureFromSpecificEnthalpy(enthalpy / mass, material);
        const double minimumEnthalpy = minimumEnthalpyJoules(material, mass);
        finite = finite && validEnthalpy(enthalpy, minimumEnthalpy);
        const double emitted = std::min(material::computeRadiativeHeatFluxWattsPerSquareMeter(
            material.emissivity, temperature, 0.0) * area * stepSeconds, enthalpy - minimumEnthalpy);
        enthalpy -= emitted;
        state.radiatedJoules += emitted;
        return phaseChange::computeMeltFraction(temperatureFromSpecificEnthalpy(enthalpy / mass, material), material.phase);
    };

    double previousFraction = coolCell(0);
    for (std::size_t face = 0; face < state.faceDepthWeights.size(); ++face) {
        const double nextFraction = coolCell(face + 1);
        const double mobileDepthWeight = std::sqrt(std::min(previousFraction, nextFraction));
        if (!adjustMobileDepth(state, face, mobileDepthWeight, massPerMeter * geometry.referenceDepthMeters)) return false;
        previousFraction = nextFraction;
    }
    return finite && std::isfinite(state.radiatedJoules);
}

} // namespace

std::optional<CoolingChannelState> advanceCoolingChannel(
    const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry, const CoolingChannelMaterial& material,
    const CoolingChannelState& state, double stepSeconds) {
    if (state.cellEnthalpiesJoules.size() != state.channel.cellSurfaceOffsetsMeters.size() ||
        state.faceDepthWeights.size() != state.channel.faceVelocitiesMetersPerSecond.size() ||
        !(state.radiatedJoules >= 0.0 && std::isfinite(state.radiatedJoules)) ||
        !std::isfinite(material.specificHeatCapacityJoulesPerKilogramKelvin) ||
        !std::isfinite(material.phase.liquidusKelvin) || !std::isfinite(material.phase.fusionEnthalpyJoulesPerKilogram) ||
        !(material.phase.solidusKelvin > 0.0 && material.phase.liquidusKelvin > material.phase.solidusKelvin &&
            material.phase.fusionEnthalpyJoulesPerKilogram >= 0.0 && material.specificHeatCapacityJoulesPerKilogramKelvin > 0.0 &&
            material.emissivity >= 0.0 && material.emissivity <= 1.0)) {
        return std::nullopt;
    }
    auto advanced = freeSurfaceChannel::advanceFreeSurfaceChannel(geometry, state.channel, stepSeconds, state.faceDepthWeights);
    if (!advanced) return std::nullopt;
    if (stepSeconds == 0.0) {
        for (std::size_t cell = 0; cell < state.cellEnthalpiesJoules.size(); ++cell) {
            const double mass = readCoolingChannelCellMassKilograms(geometry, state, cell);
            if (!validEnthalpy(state.cellEnthalpiesJoules[cell], minimumEnthalpyJoules(material, mass))) return std::nullopt;
        }
        return state;
    }
    CoolingChannelState result{std::move(*advanced), state.cellEnthalpiesJoules, state.faceDepthWeights, state.radiatedJoules};
    if (!transferLiquidEnthalpy(geometry, material, state, result, stepSeconds) ||
        !coolAndUpdateMobileDepth(geometry, material, result, stepSeconds)) return std::nullopt;
    return result;
}

} // namespace derivean::simulation::coolingChannel
