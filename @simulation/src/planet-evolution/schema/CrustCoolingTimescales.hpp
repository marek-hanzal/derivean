#pragma once

#include "chronology/constant/JulianTime.hpp"

namespace derivean::simulation::planetEvolution {

// Physical radiative cooling timescales used to bound magma-ocean and hot silicate-vapor subwindows.
struct CrustCoolingTimescales {
    double crustAndMantleLockUpSeconds = chronology::secondsPerJulianYear;
    double silicateRadiativeQuenchSeconds = 60.0;
    double meanSurfaceTemperatureKelvin = 1400.0;
};

} // namespace derivean::simulation::planetEvolution
