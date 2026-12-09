#include "conductive-heat-exchange/fn/ExchangeConductiveHeat.hpp"

#include "phase-change/fn/InvertThermalEnthalpyLoss.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::conductiveHeatExchange {

namespace {

[[nodiscard]] bool isNonnegativeFinite(double value) noexcept {
    return std::isfinite(value) && value >= 0.0;
}

} // namespace

std::optional<ConductiveHeatExchange> exchangeConductiveHeat(
    const thermalSphere::ThermalSphereProperties& reference, double firstTemperatureDropKelvin,
    double secondTemperatureDropKelvin, double capacity, double conductance, double stepSeconds) noexcept {
    const double referenceTemperature = reference.initialTemperatureKelvin;
    const auto& phase = reference.phaseChange;
    if (!isNonnegativeFinite(referenceTemperature) || !std::isfinite(firstTemperatureDropKelvin) ||
        !std::isfinite(secondTemperatureDropKelvin) || firstTemperatureDropKelvin > referenceTemperature ||
        secondTemperatureDropKelvin > referenceTemperature || !isNonnegativeFinite(capacity) || capacity == 0.0 ||
        !isNonnegativeFinite(conductance) || !isNonnegativeFinite(stepSeconds) ||
        !std::isfinite(reference.specificHeatCapacityJoulesPerKilogramKelvin) ||
        reference.specificHeatCapacityJoulesPerKilogramKelvin <= 0.0 ||
        !isNonnegativeFinite(phase.solidusKelvin) || !std::isfinite(phase.liquidusKelvin) ||
        phase.liquidusKelvin <= phase.solidusKelvin || !isNonnegativeFinite(phase.fusionEnthalpyJoulesPerKilogram)) {
        return std::nullopt;
    }
    if (conductance == 0.0 || stepSeconds == 0.0 || firstTemperatureDropKelvin == secondTemperatureDropKelvin) {
        return ConductiveHeatExchange{firstTemperatureDropKelvin, secondTemperatureDropKelvin, 0.0};
    }

    const double latentSlope = phaseChange::computeLatentEnthalpySlopeRatio(
        reference.specificHeatCapacityJoulesPerKilogramKelvin, phase);
    const auto lossEquivalent = [&](double temperatureDrop) {
        return temperatureDrop + phaseChange::computeLatentEnthalpyLossEquivalentKelvin(
            referenceTemperature, temperatureDrop, latentSlope, phase);
    };
    const auto dropFromLoss = [&](double enthalpyLoss) {
        return phaseChange::temperatureDropFromEnthalpyLossEquivalentKelvin(
            referenceTemperature, enthalpyLoss, latentSlope, phase);
    };
    const bool firstHotter = firstTemperatureDropKelvin < secondTemperatureDropKelvin;
    const double hotLoss = lossEquivalent(std::min(firstTemperatureDropKelvin, secondTemperatureDropKelvin));
    const double coldLoss = lossEquivalent(std::max(firstTemperatureDropKelvin, secondTemperatureDropKelvin));
    const double response = (stepSeconds / capacity) * conductance;
    if (!std::isfinite(hotLoss) || !std::isfinite(coldLoss) || std::isnan(response)) {
        return std::nullopt;
    }
    if (response == 0.0) {
        return ConductiveHeatExchange{firstTemperatureDropKelvin, secondTemperatureDropKelvin, 0.0};
    }
    double lowerTransfer = 0.0;
    double upperTransfer = 0.5 * coldLoss - 0.5 * hotLoss;
    double transfer = 0.0;
    // At equilibrium the enthalpy losses coincide. The implicit Fourier residual is
    // monotone up to that limit, including a change of phase within the step.
    while (true) {
        transfer = std::midpoint(lowerTransfer, upperTransfer);
        if (transfer == lowerTransfer || transfer == upperTransfer) {
            break;
        }
        const double difference = dropFromLoss(coldLoss - transfer) - dropFromLoss(hotLoss + transfer);
        if (difference > transfer / response) {
            lowerTransfer = transfer;
        } else {
            upperTransfer = transfer;
        }
    }
    const double hotDrop = dropFromLoss(hotLoss + transfer);
    const double coldDrop = dropFromLoss(coldLoss - transfer);
    const double energyTransfer = transfer * capacity;
    if (!std::isfinite(hotDrop) || !std::isfinite(coldDrop) || !std::isfinite(energyTransfer)) {
        return std::nullopt;
    }
    return firstHotter ? ConductiveHeatExchange{hotDrop, coldDrop, energyTransfer} :
        ConductiveHeatExchange{coldDrop, hotDrop, -energyTransfer};
}

} // namespace derivean::simulation::conductiveHeatExchange
