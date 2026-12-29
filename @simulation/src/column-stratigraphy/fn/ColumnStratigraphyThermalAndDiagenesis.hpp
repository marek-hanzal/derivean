#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "column-stratigraphy/schema/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/schema/HorizonThermalProfileSample.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"

#include <array>
#include <cstddef>

namespace derivean::simulation::columnStratigraphy {

// Outputs of one column's burial compaction dewatering and reactive cementation diagenesis step (all areal densities
// in [kg/m^2]). Expelled solute masses and precipitated solid masses satisfy exact per-species conservation.
struct SingleColumnDiagenesisOutput {
    double expelledPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double expelledCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double expelledSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double expelledHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double precipitatedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double precipitatedSilicaMassPerAreaKilogramsPerSquareMeter = 0.0;
    double precipitatedEvaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
};

// Outputs of one column's local layered thermal/burial decarbonation and supercritical pore-fluid dehydration step.
struct SingleColumnDecarbonationOutput {
    double decarbonatedCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double returnedCalciumOxideSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dehydratedPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dehydratedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dehydratedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dehydratedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
};

// Evaluates the 2-node-consistent serial thermal resistance geotherm and overburden pressure at every active horizon's
// midpoint (Moho 0 -> exposed surface activeUnitCount - 1), also exporting the gathered units and initial physical
// properties so diagenesis and decarbonation avoid re-gathering the 21 SoA horizon vectors.
[[nodiscard]] HorizonThermalProfileSample evaluateColumnHorizonThermalProfileWithUnits(
    const ColumnStratigraphyState& state, std::size_t columnIndex, double surfaceTemperatureKelvin,
    double crustTemperatureKelvin, double surfaceLiquidFraction, double basalHeatFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared,
    std::array<StratigraphicHorizonUnit, maximumStratigraphicUnitsPerColumn>& unitsOut,
    std::array<HorizonPhysicalProperties, maximumStratigraphicUnitsPerColumn>& initialPropertiesOut,
    double mantleTemperatureKelvin = 0.0, double lithosphereThicknessMeters = 0.0) noexcept;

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
    double lithosphereThicknessMeters = 0.0, double precomputedCompactionRelaxation = -1.0) noexcept;

// Evolves local horizon-resolved thermal/burial decarbonation (Harker & Tuttle 1956; Kerrick & Connolly 2001) and
// supercritical/metamorphic pore-fluid dehydration strictly from each horizon's local temperature, overburden pressure,
// and local molten crust contact.
[[nodiscard]] SingleColumnDecarbonationOutput evolveSingleColumnLayeredDecarbonationAndDehydration(
    ColumnStratigraphyState& state, std::size_t columnIndex, double surfaceTemperatureKelvin,
    double crustTemperatureKelvin, double surfaceLiquidFraction, double basalHeatFluxWattsPerSquareMeter,
    double surfaceGravityMetersPerSecondSquared, double durationSeconds, double mantleTemperatureKelvin = 0.0,
    double lithosphereThicknessMeters = 0.0) noexcept;

} // namespace derivean::simulation::columnStratigraphy
