#include "thermal-buoyancy-inspector/fn/MakeThermalBuoyancyReference.hpp"

#include "gravity/fn/ComputeHomogeneousSphereGravity.hpp"
#include "thermal-column-pair-inspector/constant/ReferenceThermalColumnPair.hpp"
#include "thermal-column-pair/fn/EvaluateThermalColumnPair.hpp"
#include "thermal-convection/constant/ReferenceSilicateConvection.hpp"

#include <numeric>

namespace derivean::application::ui {

std::optional<ThermalBuoyancyReference> makeThermalBuoyancyReference() {
    const auto columns = makeReferenceThermalColumnPair();
    const auto readings = simulation::thermalColumnPair::evaluateThermalColumnPair(columns, 100.0 * orbit::secondsPerDay);
    if (!readings) {
        return std::nullopt;
    }

    // At the prior experiment's 100-day checkpoint both lower cells are fully liquid.
    const auto& material = columns.materialReference;
    const double warmTemperature = readings->first.lowerTemperatureKelvin;
    const double coolTemperature = readings->second.lowerTemperatureKelvin;
    if (!(warmTemperature > coolTemperature && coolTemperature >= material.phaseChange.liquidusKelvin)) {
        return std::nullopt;
    }
    const double ambientTemperature = std::midpoint(warmTemperature, coolTemperature);
    const double centerDepth = 1.5 * columns.cellSideMeters;
    const double gravity = simulation::gravity::computeHomogeneousSphereGravityMetersPerSecondSquared(
        material.radiusMeters - centerDepth, material.densityKilogramsPerCubicMeter);
    return ThermalBuoyancyReference{
        columns.cellSideMeters, centerDepth, gravity, material.densityKilogramsPerCubicMeter, ambientTemperature,
        simulation::thermalConvection::referenceSilicateConvection.volumetricThermalExpansionPerKelvin,
        {ambientTemperature, warmTemperature, coolTemperature},
    };
}

} // namespace derivean::application::ui
