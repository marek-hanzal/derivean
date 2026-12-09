#include "shear-fracture/fn/AdvanceCoupledShear.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::shearFracture {

namespace {

[[nodiscard]] double bandStress(const ShearBandReading& band, double supportOffsetMeters,
    double stiffness, double frictionLimit) noexcept {
    const double trial = stiffness * (supportOffsetMeters - band.slipMeters);
    return band.fractureAgeSeconds ? std::clamp(trial, -frictionLimit, frictionLimit) : trial;
}

[[nodiscard]] double forceBalancedOffset(const CoupledShearReading& state, double drive, double stiffness,
    const std::array<double, 2>& frictionLimits) noexcept {
    const double shallowSlip = state.bands[0].slipMeters;
    const double deepSlip = state.bands[1].slipMeters;
    const double stuckOffset = std::midpoint(drive, std::midpoint(shallowSlip, deepSlip));
    const auto forceResidual = [&](double offset) {
        return stiffness * (drive - offset) - std::midpoint(
            bandStress(state.bands[0], offset, stiffness, frictionLimits[0]),
            bandStress(state.bands[1], offset, stiffness, frictionLimits[1]));
    };
    const auto canSlide = [&](std::size_t index) {
        const auto& band = state.bands[index];
        return band.fractureAgeSeconds &&
            std::abs(stiffness * (stuckOffset - band.slipMeters)) > frictionLimits[index];
    };
    if (!canSlide(0) && !canSlide(1)) return stuckOffset;

    // The common support keeps the residual strictly monotone even with both bands sliding.
    double lower = std::min({drive, shallowSlip, deepSlip});
    double upper = std::max({drive, shallowSlip, deepSlip});
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        const double middle = std::midpoint(lower, upper);
        const double residual = forceResidual(middle);
        if (residual == 0.0 || middle == lower || middle == upper) return middle;
        if (residual > 0.0) lower = middle;
        else upper = middle;
    }
    return std::midpoint(lower, upper);
}

[[nodiscard]] CoupledShearReading relax(CoupledShearReading state, double drive, double stiffness,
    const std::array<double, 2>& frictionLimits) noexcept {
    const double supportOffset = forceBalancedOffset(state, drive, stiffness, frictionLimits);
    const double supportStretch = drive - supportOffset;
    state.attached = true;
    state.imposedOffsetMeters = drive;
    state.elasticEnergyJoulesPerSquareMeter = 0.5 * stiffness * supportStretch * supportStretch;
    for (std::size_t index = 0; index < state.bands.size(); ++index) {
        auto& band = state.bands[index];
        const double trialStress = stiffness * (supportOffset - band.slipMeters);
        band.stressPascals = bandStress(band, supportOffset, stiffness, frictionLimits[index]);
        const double increment = (trialStress - band.stressPascals) / stiffness;
        band.slipMeters += increment;
        state.frictionHeatJoulesPerSquareMeter += 0.5 * std::abs(increment * band.stressPascals);
        state.elasticEnergyJoulesPerSquareMeter += 0.25 * band.stressPascals * band.stressPascals / stiffness;
    }
    return state;
}

[[nodiscard]] double releasedAfterFriction(const CoupledShearReading& before, const CoupledShearReading& after) noexcept {
    return (before.elasticEnergyJoulesPerSquareMeter - after.elasticEnergyJoulesPerSquareMeter) -
        (after.frictionHeatJoulesPerSquareMeter - before.frictionHeatJoulesPerSquareMeter);
}

[[nodiscard]] std::optional<CoupledShearReading> tryFracture(const CoupledShearReading& driven,
    double stiffness, const std::array<double, 2>& frictionLimits, double separationWork, double fractureAge) noexcept {
    const double cost = 0.5 * separationWork;
    // The order resolves simultaneous candidates in favor of the shallow band.
    for (std::size_t index = 0; index < driven.bands.size(); ++index) {
        const auto& band = driven.bands[index];
        if (band.fractureAgeSeconds || std::abs(band.stressPascals) <= frictionLimits[index]) continue;
        auto candidate = driven;
        candidate.bands[index].fractureAgeSeconds = fractureAge;
        candidate = relax(candidate, driven.imposedOffsetMeters, stiffness, frictionLimits);
        const double available = releasedAfterFriction(driven, candidate);
        if (available < cost) continue;
        candidate.fractureWorkJoulesPerSquareMeter += cost;
        candidate.releasedMechanicalEnergyJoulesPerSquareMeter += available - cost;
        if (index == 0) {
            candidate.deeperStressChangeAtShallowFracturePascals =
                candidate.bands[1].stressPascals - driven.bands[1].stressPascals;
        }
        return candidate;
    }
    return std::nullopt;
}

} // namespace

CoupledShearReading advanceCoupledShear(CoupledShearReading previous, double imposedOffsetMeters, double stiffness,
    const std::array<double, 2>& frictionLimits, double separationWork, std::optional<double> fractureAge) noexcept {
    // Change the confining stress at fixed drive before applying the new end displacement.
    const auto rested = previous.attached ? relax(previous, previous.imposedOffsetMeters, stiffness, frictionLimits) : previous;
    auto driven = relax(rested, imposedOffsetMeters, stiffness, frictionLimits);
    driven.releasedMechanicalEnergyJoulesPerSquareMeter += std::max(0.0, releasedAfterFriction(previous, rested));
    driven.drivingWorkJoulesPerSquareMeter -= releasedAfterFriction(rested, driven);
    if (!fractureAge) return driven;

    for (std::size_t event = 0; event < driven.bands.size(); ++event) {
        const auto candidate = tryFracture(driven, stiffness, frictionLimits, separationWork, *fractureAge);
        if (!candidate) break;
        driven = *candidate;
    }
    return driven;
}

CoupledShearReading unloadCoupledShear(CoupledShearReading state) noexcept {
    state.releasedMechanicalEnergyJoulesPerSquareMeter += state.elasticEnergyJoulesPerSquareMeter;
    state.elasticEnergyJoulesPerSquareMeter = 0.0;
    state.attached = false;
    state.imposedOffsetMeters = 0.0;
    for (auto& band : state.bands) band.stressPascals = 0.0;
    return state;
}

} // namespace derivean::simulation::shearFracture
