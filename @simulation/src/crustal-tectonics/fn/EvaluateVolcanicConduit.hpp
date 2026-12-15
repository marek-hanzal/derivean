#pragma once

#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"

namespace derivean::simulation::crustalTectonics {

// Evaluates smooth C^1 volcanic conduit transmittance in [0, 1] across extensional rifts,
// upwelling mantle plumes, and convergent subduction arcs from live local overpressure and anomaly.
[[nodiscard]] double computeVolcanicConduitTransmittance(
    const TectonicColumnDiagnostics& columnDiagnostics, double radialUpwellingSpeedMetersPerSecond,
    double sourceTemperatureKelvin, double meanUpperMantleTemperatureKelvin, double standardDeviationTemperatureKelvin,
    double magmaOverpressurePascals, double cohesionPascals) noexcept;

} // namespace derivean::simulation::crustalTectonics
