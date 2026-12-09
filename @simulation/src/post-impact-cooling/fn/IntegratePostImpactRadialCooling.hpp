#pragma once

#include "mixture-radial-cooling/fn/IntegrateMixtureRadialCooling.hpp"
#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-cooling/schema/PostImpactCoolingSetup.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] inline std::optional<mixtureRadialCooling::MixtureCoolingBoundary> integratePostImpactRadialCooling(
    PostImpactCoolingSetup& setup, double elapsedSeconds, double emissivity, MantleConvection convection,
    const mixtureRadialCooling::ObserveCoolingStep& observeStep = {}) {
    const auto prepareStep = convection == MantleConvection::Enabled ? preparePostImpactConvection : nullptr;
    if (prepareStep != nullptr) {
        initializeMantleAdiabat(setup.shells);
    }
    return mixtureRadialCooling::integrateMixtureRadialCooling(setup.enthalpyTable, setup.shells,
        mantlePotentialTemperatureKelvin, setup.surfaceResistance, emissivity,
        setup.firstStepSeconds, setup.stepGrowth, elapsedSeconds, prepareStep, observeStep);
}

} // namespace derivean::simulation::postImpact
