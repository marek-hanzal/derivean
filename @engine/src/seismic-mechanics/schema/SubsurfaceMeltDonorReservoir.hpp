#pragma once

#include <cstdint>

namespace derivean::engine::seismicMechanics {

// Finite transferable subsurface melt reservoir tracked per ruptured physical L_surface cell so repeated seismic
// fissures deplete authoritative donor inventory monotonically down to exact 0.0 exhaustion.
struct SubsurfaceMeltDonorReservoir {
    std::uint32_t donorCellIndex = 0U;
    double initialVolumeCubicMeters = 0.0;
    double remainingVolumeCubicMeters = 0.0;
    double initialMassKilograms = 0.0;
    double remainingMassKilograms = 0.0;
    double initialEnthalpyJoules = 0.0;
    double remainingEnthalpyJoules = 0.0;
    double meltTemperatureKelvin = 0.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double densityKilogramsPerCubicMeter = 2950.0;
    double specificHeatJoulesPerKilogramKelvin = 1200.0;
    double latentHeatOfFusionJoulesPerKilogram = 4.0e5;
    double liquidMassFraction = 0.0;
};

// Single conserved donor-to-fissure/flow melt extrusion transaction: both fissure floor geometry/incandescence
// and LocalSurfaceFlowPatch mass/enthalpy injection derive strictly from this exact withdrawn budget.
struct ConservedFissureMeltTransaction {
    std::uint32_t donorCellIndex = 0U;
    bool authorized = false;
    double withdrawnVolumeCubicMeters = 0.0;
    double withdrawnMassKilograms = 0.0;
    double withdrawnEnthalpyJoules = 0.0;
    double meltTemperatureKelvin = 0.0;
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double densityKilogramsPerCubicMeter = 2950.0;
    double specificHeatJoulesPerKilogramKelvin = 1200.0;
    double latentHeatOfFusionJoulesPerKilogram = 4.0e5;
    double liquidMassFraction = 0.0;
    double derivedFissureFillDepthMeters = 0.0;
};

} // namespace derivean::engine::seismicMechanics
