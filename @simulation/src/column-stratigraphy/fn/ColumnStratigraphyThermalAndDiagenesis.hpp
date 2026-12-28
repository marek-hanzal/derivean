#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "column-stratigraphy/schema/HorizonThermalProfileSample.hpp"

#include <cstddef>

namespace derivean::simulation::columnStratigraphy {

// Outputs of one column's burial compaction dewatering and reactive cementation diagenesis step (all areal densities
// in [kg/m^2]).
struct SingleColumnDiagenesisOutput {
    double expelledPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
};

// Outputs of one column's local layered thermal/burial decarbonation and supercritical pore-fluid dehydration step.
struct SingleColumnDecarbonationOutput {
    double decarbonatedCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dehydratedPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
};

// Evaluates the 2-node-consistent serial thermal resistance geotherm and overburden pressure at every active horizon's
// midpoint (Moho 0 -> exposed surface activeUnitCount - 1), accounting for porous thermal blanketing and local molten
// crust contact.
[[nodiscard]] HorizonThermalProfileSample evaluateColumnHorizonThermalProfile(
    const ColumnStratigraphyState& state, std::size_t columnIndex, double surfaceTemperatureKelvin,
    double crustTemperatureKelvin, double surfaceLiquidFraction, double basalHeatFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared, double mantleTemperatureKelvin = 0.0,
    double lithosphereThicknessMeters = 0.0) noexcept;

// Evolves Sclater & Christie (1980) mechanical burial compaction dewatering (expelling excess pore fluid upward across
// horizons and out the free surface), Walderhaug (1996) + Steefel & Lasaga (1994) reactive-solute cementation, and
// greenschist-facies metamorphic recrystallization (shrinking clastic sub-partitions back to crystalline basement).
[[nodiscard]] SingleColumnDiagenesisOutput evolveSingleColumnStratigraphyDiagenesis(
    ColumnStratigraphyState& state, std::size_t columnIndex, double surfaceTemperatureKelvin,
    double crustTemperatureKelvin, double surfaceLiquidFraction, double basalHeatFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared, double durationSeconds, double mantleTemperatureKelvin = 0.0,
    double lithosphereThicknessMeters = 0.0) noexcept;

// Evolves local horizon-resolved thermal/burial decarbonation (Harker & Tuttle 1956; Kerrick & Connolly 2001) and
// supercritical/metamorphic pore-fluid dehydration strictly from each horizon's local temperature, overburden pressure,
// and local molten crust contact.
[[nodiscard]] SingleColumnDecarbonationOutput evolveSingleColumnLayeredDecarbonationAndDehydration(
    ColumnStratigraphyState& state, std::size_t columnIndex, double surfaceTemperatureKelvin,
    double crustTemperatureKelvin, double surfaceLiquidFraction, double basalHeatFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared, double durationSeconds, double mantleTemperatureKelvin = 0.0,
    double lithosphereThicknessMeters = 0.0) noexcept;

} // namespace derivean::simulation::columnStratigraphy
