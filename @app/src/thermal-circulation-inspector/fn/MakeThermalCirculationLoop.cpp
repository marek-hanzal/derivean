#include "thermal-circulation-inspector/fn/MakeThermalCirculationLoop.hpp"

#include "elastic-sample-inspector/constant/ElasticSampleFluidGap.hpp"
#include "thermal-convection/constant/ReferenceSilicateConvection.hpp"
#include "thermal-expansion/fn/ComputeThermalDensityChange.hpp"

namespace derivean::application::ui {

std::optional<simulation::thermalCirculation::ThermalCirculationLoop> makeThermalCirculationLoop(
    const ThermalBuoyancyReference& reference, double leftTemperatureKelvin, double rightTemperatureKelvin) noexcept {
    const auto densityDifference = [&](double temperatureKelvin) {
        return simulation::thermalExpansion::computeThermalDensityChangeKilogramsPerCubicMeter(
            reference.ambientDensityKilogramsPerCubicMeter, reference.volumetricThermalExpansionPerKelvin,
            reference.ambientTemperatureKelvin, temperatureKelvin);
    };
    const auto leftDifference = densityDifference(leftTemperatureKelvin);
    const auto rightDifference = densityDifference(rightTemperatureKelvin);
    if (!leftDifference || !rightDifference) {
        return std::nullopt;
    }

    return simulation::thermalCirculation::ThermalCirculationLoop{
        reference.cellSideMeters, reference.cellSideMeters, elasticSampleSideMeters, elasticSampleFluidGapMeters,
        reference.ambientDensityKilogramsPerCubicMeter + *leftDifference,
        reference.ambientDensityKilogramsPerCubicMeter + *rightDifference,
        reference.gravityMetersPerSecondSquared, simulation::thermalConvection::referenceSilicateConvection.meltDynamicViscosityPascalSeconds,
    };
}

} // namespace derivean::application::ui
