#include "fault-response/fn/FaultResponse.hpp"

#include "fault-response/fn/FaultFriction.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

using fault::normalModulusPascals;
using fault::shearStrain;

bool validLoading(const FaultLoading& loading) noexcept {
    const auto& strength = loading.strength;
    return std::isfinite(loading.normalDisplacementMeters) && std::isfinite(loading.strikeDisplacementMeters) &&
           std::isfinite(loading.verticalDisplacementMeters) && loading.sampleLengthMeters > 0. &&
           std::isfinite(loading.sampleLengthMeters) && loading.durationSeconds > 0. &&
           std::isfinite(loading.durationSeconds) && loading.confinementPascals >= 0. &&
           loading.strikeShearFactor > 0. && std::isfinite(loading.strikeShearFactor) &&
           std::isfinite(loading.confinementPascals) && strength.dynamicViscosityPascalSeconds > 0. &&
           std::isfinite(strength.dynamicViscosityPascalSeconds) && strength.shearModulusPascals >= 0. &&
           std::isfinite(normalModulusPascals(strength)) && strength.tensileStrengthPascals >= 0. &&
           std::isfinite(strength.tensileStrengthPascals) && strength.shearStrengthPascals >= 0. &&
           std::isfinite(strength.shearStrengthPascals);
}

void recordTrial(FaultResponseStep& step, const FaultResponse& trial, const SilicateStrength& strength) noexcept {
    step.trialNormalStressPascals = normalModulusPascals(strength) * trial.elasticNormalStrain;
    step.trialShearStressPascals = strength.shearModulusPascals * shearStrain(trial);
}

void retainInterval(FaultLoading& loading, double fraction) noexcept {
    loading.normalDisplacementMeters *= fraction;
    loading.strikeDisplacementMeters *= fraction;
    loading.verticalDisplacementMeters *= fraction;
    loading.durationSeconds *= fraction;
}

void freeMotion(FaultResponse& response, const FaultLoading& loading, double fraction) noexcept {
    response.openingMeters += loading.normalDisplacementMeters * fraction;
    response.strikeSlipMeters += loading.strikeDisplacementMeters * fraction;
    response.verticalSlipMeters += loading.verticalDisplacementMeters * fraction;
}

bool advanceFractured(FaultResponseStep& step, FaultLoading loading) noexcept {
    auto& response = step.response;
    if (response.openingMeters == 0.) {
        // Instantaneous unloading after rupture or a change of confinement.
        fault::unloadContact(step, loading);
    }
    if (loading.durationSeconds == 0.) {
        return true;
    }
    if (response.openingMeters > 0.) {
        const double endGap = response.openingMeters + loading.normalDisplacementMeters;
        if (endGap >= 0.) {
            freeMotion(response, loading, 1.);
            return true;
        }
        // Only motion after the two walls meet can load the springs.
        const double closedFraction = endGap / loading.normalDisplacementMeters;
        freeMotion(response, loading, -response.openingMeters / loading.normalDisplacementMeters);
        response.openingMeters = 0.;
        retainInterval(loading, closedFraction);
        loading.normalDisplacementMeters = endGap;
    }
    if (loading.confinementPascals == 0. && response.elasticNormalStrain == 0. &&
        loading.normalDisplacementMeters >= 0.) {
        freeMotion(response, loading, 1.);
        return true;
    }
    const auto trial = fault::trialResponse(response, loading);
    if (!trial) {
        return false;
    }
    if (!step.tensileFailure && !step.shearFailure) {
        recordTrial(step, *trial, loading.strength);
    }
    const double unloaded = loading.confinementPascals / normalModulusPascals(loading.strength);
    const double elapsed = fault::elapsedRelaxationTimes(loading);
    if (trial->elasticNormalStrain > unloaded) {
        const double fraction =
            (unloaded - response.elasticNormalStrain) / (trial->elasticNormalStrain - response.elasticNormalStrain);
        const double closed = fault::elapsedFraction(fraction, elapsed);
        auto atOpening = fault::interpolateTrial(response, *trial, fraction);
        atOpening.elasticNormalStrain = unloaded;
        fault::slideContact(step, atOpening, loading, closed * elapsed);
        response.elasticNormalStrain = 0.;
        freeMotion(response, loading, 1. - closed);
    } else {
        fault::slideContact(step, *trial, loading, elapsed);
    }
    return true;
}

bool advanceBonded(FaultResponseStep& step, FaultLoading loading) noexcept {
    const auto trial = fault::trialResponse(step.response, loading);
    if (!trial) {
        return false;
    }
    const auto& strength = loading.strength;
    recordTrial(step, *trial, strength);
    const auto& previous = step.response;
    const double normalLimit =
        (strength.tensileStrengthPascals + loading.confinementPascals) / normalModulusPascals(strength);
    const double shearLimit = strength.shearStrengthPascals / strength.shearModulusPascals;
    const bool tensileOverload = trial->elasticNormalStrain > normalLimit;
    const bool shearOverload = shearStrain(*trial) > shearLimit;
    if (previous.elasticNormalStrain > normalLimit || shearStrain(previous) > shearLimit) {
        // A changed material state may already exceed the new limits.
        step.tensileFailure = previous.elasticNormalStrain > normalLimit;
        step.shearFailure = shearStrain(previous) > shearLimit;
        recordTrial(step, previous, strength);
    } else if (tensileOverload || shearOverload) {
        const double tension = tensileOverload ? (normalLimit - previous.elasticNormalStrain) /
                                                     (trial->elasticNormalStrain - previous.elasticNormalStrain)
                                               : 1.;
        const double shear = shearOverload ? fault::shearExitFraction(previous, *trial, shearLimit, shearLimit) : 1.;
        step.tensileFailure = tensileOverload && tension <= shear;
        step.shearFailure = shearOverload && shear <= tension;
        const double first = std::min(tension, shear);
        step.response = fault::interpolateTrial(previous, *trial, first);
        step.failureFraction = fault::elapsedFraction(first, fault::elapsedRelaxationTimes(loading));
        retainInterval(loading, 1. - step.failureFraction);
    } else {
        step.response = *trial;
        return true;
    }
    step.response.fractured = true;
    return advanceFractured(step, loading);
}

} // namespace

bool validFaultResponse(const FaultResponse& response) noexcept {
    return std::isfinite(response.elasticNormalStrain) && std::isfinite(response.elasticStrikeStrain) &&
           std::isfinite(response.elasticVerticalStrain) && std::isfinite(response.openingMeters) &&
           response.openingMeters >= 0. && std::isfinite(response.strikeSlipMeters) &&
           std::isfinite(response.verticalSlipMeters) &&
           (response.fractured ||
            (response.openingMeters == 0. && response.strikeSlipMeters == 0. && response.verticalSlipMeters == 0.)) &&
           (response.openingMeters == 0. || (response.elasticNormalStrain == 0. && response.elasticStrikeStrain == 0. &&
                                             response.elasticVerticalStrain == 0.));
}

std::optional<FaultResponseStep> advanceFaultResponse(const FaultResponse& previous,
                                                      const FaultLoading& loading) noexcept {
    if (!validFaultResponse(previous) || !validLoading(loading)) {
        return {};
    }
    // Disconnected crystals lose the material contact itself. Relaxation
    // of stress in a connected framework never erases a fracture.
    if (loading.strength.shearModulusPascals == 0.) {
        return FaultResponseStep{};
    }
    FaultResponseStep step{previous};
    const bool advanced = previous.fractured ? advanceFractured(step, loading) : advanceBonded(step, loading);
    if (!advanced || !validFaultResponse(step.response) || !std::isfinite(step.trialNormalStressPascals) ||
        !std::isfinite(step.trialShearStressPascals) || !std::isfinite(step.releasedEnergyJoulesPerSquareMeter) ||
        !std::isfinite(step.failureFraction)) {
        return {};
    }
    return step;
}

} // namespace derivean::simulation::planet
