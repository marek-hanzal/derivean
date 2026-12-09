#include "free-surface-thermal-onset/fn/ObserveFreeSurfaceThermalOnset.hpp"

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-thermal-load-transfer/fn/ReadFreeSurfaceThermalLoadTransfer.hpp"
#include "free-surface-thermal-onset/constant/FreeSurfaceThermalStrength.hpp"
#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "thermal-fracture-onset/fn/ReadThermalFractureOnset.hpp"
#include "thermal-fracture-release/fn/EvaluateThermalFractureRelease.hpp"
#include "thermoelastic-restraint/fn/EvaluateThermoelasticRestraint.hpp"

#include <utility>

namespace derivean::application::freeSurfaceThermalOnset {

void observeFreeSurfaceThermalOnset(FreeSurfaceThermalOnsetHistory& history,
    std::span<const simulation::thermoelasticRestraint::ThermoelasticSection> sections, double elapsedSeconds) {
    using namespace freeSurfaceLab;
    using namespace simulation::thermoelasticRestraint;
    using namespace simulation::silicateElasticity;
    if (history.lowerStrengthFailure && history.upperStrengthFailure && history.connectedStripTransfer) return;
    constexpr double youngModulus = forsteriteYoungModulusPascalsAt1200Kelvin;
    const auto restraint = evaluateThermoelasticRestraint(sections, channelGeometry.cellLengthMeters, youngModulus);
    if (!restraint) return;
    history.hasConnectedSkin = true;
    const auto recordFirstFailure = [&](std::optional<FreeSurfaceThermalFailure>& failure, double strengthPascals) {
        if (failure) return;
        auto onset = simulation::thermalFractureOnset::readThermalFractureOnset(
            sections, *restraint, channelGeometry.widthMeters, strengthPascals, elapsedSeconds);
        if (!onset) return;
        const auto release = simulation::thermalFractureRelease::evaluateThermalFractureRelease(
            sections, *onset, channelGeometry.widthMeters,
            simulation::postImpact::olivineSingleCleavageSurfaceEnergyJoulesPerSquareMeter);
        if (release) failure = FreeSurfaceThermalFailure{std::move(*onset), *release};
    };
    recordFirstFailure(history.lowerStrengthFailure, lowerCoolingTensileStrengthPascals);
    recordFirstFailure(history.upperStrengthFailure, upperCoolingTensileStrengthPascals);
    if (history.lowerStrengthFailure && !history.connectedStripTransfer) {
        history.connectedStripTransfer = freeSurfaceThermalLoadTransfer::readFreeSurfaceThermalLoadTransfer(
            sections, *restraint, youngModulus, elapsedSeconds);
    }
}

} // namespace derivean::application::freeSurfaceThermalOnset
