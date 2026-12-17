#pragma once

#include "solar-corona/schema/SolarCoronaDensityModel.hpp"
#include "solar-corona/schema/SolarCoronaState.hpp"
#include "time/schema/SimulationClock.hpp"

namespace derivean::simulation::astronomy {

[[nodiscard]] SolarCoronaState evaluateSolarCorona(
    const time::SimulationClock& confirmedClock, double wrappedEarthSpinPhaseRadians,
    SolarCoronaDensityModel densityModel = SolarCoronaDensityModel::PredictiveScienceEclipse2020,
    double initialEpochAgeSeconds = 0.0) noexcept;

} // namespace derivean::simulation::astronomy
