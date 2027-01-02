// Parallel sparse Jacobi crustal differentiation: mid-ocean ridge decompression mafic emplacement, adiabatic
// decompression melting beneath buoyant mantle upwellings & thinned rifts (White & McKenzie 1995; McKenzie & Bickle
// 1988; Katz et al. 2003), semigroup-invariant subduction recycling, nonlinear Rayleigh-Taylor lower-crustal eclogite
// delamination, fractal Archean proto-craton nucleation, and overriding-plate arc melt routing with 1T == NT parity.
#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMelting.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-tectonics/schema/CrustalDifferentiationWorkspace.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics {

inline void recomputeColumnCrustAndMantleTemperaturesWithInverseArea(planetColumns::PlanetColumns& columns,
                                                                     std::uint32_t cellIndex,
                                                                     double inverseAreaPerSquareMeter) noexcept {
    const double mantleMass = columns.mantleMassKilograms[cellIndex];
    const double basaltMass = columns.basaltMassKilograms[cellIndex];
    const double felsicMass = columns.felsicMassKilograms[cellIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[cellIndex];
    const double crustMass = basaltMass + felsicMass + surfaceIronMass;

    columns.mantleTemperatureKelvin[cellIndex] =
        mantleMass > 0.0
            ? planetColumns::invertMantleSpecificEnthalpy(columns.mantleInternalEnergyJoules[cellIndex] / mantleMass)
                  .temperatureKelvin
            : 0.0;
    columns.basaltThicknessMeters[cellIndex] =
        (basaltMass * inverseAreaPerSquareMeter) / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    columns.felsicThicknessMeters[cellIndex] =
        (felsicMass * inverseAreaPerSquareMeter) / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

    if (crustMass > 0.0) {
        const double inverseCrustMass = 1.0 / crustMass;
        const double felsicFraction = std::clamp(felsicMass * inverseCrustMass, 0.0, 1.0);
        const double ironFraction =
            surfaceIronMass > 0.0 ? std::clamp(surfaceIronMass * inverseCrustMass, 0.0, 1.0) : 0.0;
        const auto state = planetColumns::invertCrustSpecificEnthalpy(
            columns.crustInternalEnergyJoules[cellIndex] * inverseCrustMass, felsicFraction, ironFraction);
        columns.crustTemperatureKelvin[cellIndex] = state.temperatureKelvin;
        columns.surfaceLiquidFraction[cellIndex] = state.liquidFraction;
    }
}

inline void recomputeColumnCrustAndMantleTemperatures(planetColumns::PlanetColumns& columns,
                                                      std::uint32_t cellIndex) noexcept {
    const double inverseArea = 1.0 / std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, cellIndex, inverseArea);
}

// Parallel order-independent sparse Jacobi differentiation pass (White, McKenzie & O'Nions 1992; White & McKenzie
// 1995; McKenzie & Bickle 1988; Katz, Spiegelman & Langmuir 2003; Rapp & Watson 1995; Moyen & Martin 2012; Ito &
// Kennedy 1971; Stern 2002; Profeta et al. 2015; Cloos 1993; Clift & Vannucchi 2004; Stern & Scholl 2010; Detrick &
// Crough 1978).
void differentiateCrustalColumnsSubstep(planetColumns::PlanetColumns& columns, double ridgeRateFactor,
                                        double subductionRateFactor, CrustalDifferentiationWorkspace& workspace,
                                        ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue = nullptr,
                                        const planetColumns::CompactColumnGridGeometry* externalGeometry = nullptr,
                                        double archeanTtgRateFactor = 0.0, double decompressionMeltRateFactor = 0.0,
                                        ColumnSurfaceResurfacingOutput* surfaceResurfacingOut = nullptr,
                                        std::span<const double> cellEdgeSubductedBasaltMassKilograms = {},
                                        std::span<const double> cellExtensionalDivergenceGate = {},
                                        std::span<const double> cellLateralDivergenceFraction = {},
                                        double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds,
                                        double precomputedPlanetaryHydrationFraction = -1.0);

} // namespace derivean::simulation::columnTectonics
