#pragma once

#include "crustal-tectonics/schema/FaultRegime.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::simulation::crustalTectonics {

// Per-column lithospheric deformation, Anderson fault geometry, volcanism, and convective heat-flux diagnostics.
struct TectonicColumnDiagnostics {
    FaultRegime faultRegime = FaultRegime::none;
    double faultDipRadians = 0.0;
    core::Vector3Double faultStrikeDirectionUnit{};
    double horizontalDivergencePerSecond = 0.0;
    double shearStrainRatePerSecond = 0.0;
    double deviatoricStressPascals = 0.0;
    double yieldStressPascals = 0.0;
    double brittleDuctileTransitionDepthMeters = 0.0;
    double volcanicEruptionRateMetersPerSecond = 0.0;
    double convectiveHeatFluxWattsPerSquareMeter = 0.0;

    bool operator==(const TectonicColumnDiagnostics&) const = default;
};

} // namespace derivean::simulation::crustalTectonics
