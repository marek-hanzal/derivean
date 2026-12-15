#pragma once

#include "math/schema/Vector3Double.hpp"
#include "solar-corona/schema/SolarCoronaDensityModel.hpp"

namespace derivean::simulation::astronomy {

struct SolarCoronaState {
    // Basis columns for solar-centered heliographic Cartesian vectors in the
    // planet-fixed frame. Positive longitude goes from the prime axis to the 90-degree axis.
    math::Vector3Double primeMeridianDirectionUnit{1.0, 0.0, 0.0};
    math::Vector3Double positiveLongitudeDirectionUnit{0.0, 0.0, -1.0};
    math::Vector3Double northDirectionUnit{0.0, 1.0, 0.0};
    double wrappedPrimeMeridianAngleRadians = 0.0;
    SolarCoronaDensityModel densityModel = SolarCoronaDensityModel::PredictiveScienceEclipse2020;
};

} // namespace derivean::simulation::astronomy
