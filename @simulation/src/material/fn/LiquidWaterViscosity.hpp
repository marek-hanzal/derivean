#pragma once

#ifdef __cplusplus
#include <algorithm>
#include <cmath>

namespace derivean::simulation::material {
using WaterViscosityScalar = double;
#else
typedef float WaterViscosityScalar;
#endif

// Pátek et al. (2009), Eq. (7) and Table 5, adopted by IAPWS SR6-08(2011).
// The temperature-only continuum uses the 0.1 MPa liquid correlation. Outside its
// validity interval, hold the nearest endpoint for liquid columns the phase model retains.
inline WaterViscosityScalar computeLiquidWaterViscosityPascalSeconds(WaterViscosityScalar temperatureKelvin)
#ifdef __cplusplus
    noexcept
#endif
{
#ifdef __cplusplus
    using std::clamp;
    using std::exp2;
    using std::log2;
#endif
    const WaterViscosityScalar reducedTemperature =
        clamp(temperatureKelvin, WaterViscosityScalar(253.15), WaterViscosityScalar(383.15)) /
        WaterViscosityScalar(300.0);
    const WaterViscosityScalar logReducedTemperature = log2(reducedTemperature);
    const WaterViscosityScalar viscosityMicropascalSeconds =
        WaterViscosityScalar(280.68) * exp2(WaterViscosityScalar(-1.9) * logReducedTemperature) +
        WaterViscosityScalar(511.45) * exp2(WaterViscosityScalar(-7.7) * logReducedTemperature) +
        WaterViscosityScalar(61.131) * exp2(WaterViscosityScalar(-19.6) * logReducedTemperature) +
        WaterViscosityScalar(0.45903) * exp2(WaterViscosityScalar(-40.0) * logReducedTemperature);
    return WaterViscosityScalar(1.0e-6) * viscosityMicropascalSeconds;
}

#ifdef __cplusplus
} // namespace derivean::simulation::material
#endif
