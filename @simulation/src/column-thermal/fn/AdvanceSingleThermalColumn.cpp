#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnThermal::detail {

ColumnThermalTotals evolveSingleThermalColumnSubstep(
    planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double totalSolidAngle,
    double coreAreaSquareMeters, double coreBoundaryLayerThicknessMeters, double mantleDepthMeters,
    double coreTemperatureKelvin, double rawLatitudeFactor, double localGreenhouseBlanketingFactor,
    double atmosphericInfraredOpticalDepth, double atmosphericShortwaveAlbedo, double meanBareBondAlbedo,
    double globalEffectiveBondAlbedo, double lateralHeatFluxWattsPerSquareMeter, double terrestrialSnowCoverFraction,
    bool atmosphereActive, const ThermalSubstepForcing& substep) noexcept {
    const auto& grid = *columns.grid;
    const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
    const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
    const double solidAngleFraction = solidAngle / totalSolidAngle;
    const double columnCoreBoundaryAreaSquareMeters = coreAreaSquareMeters * solidAngleFraction;

    const double mantleMass = columns.mantleMassKilograms[columnIndex];
    const double basaltMass = columns.basaltMassKilograms[columnIndex];
    const double felsicMass = columns.felsicMassKilograms[columnIndex];
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, columnIndex);
    const double totalSilicateMass = mantleMass + bulk.silicateMassKilograms;
    const double felsicFraction = bulk.felsicMassFraction;
    const double ironFraction = bulk.ironMassFraction;
    const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
    const double stratifiedCrustThickness = (columnIndex < columns.crustalTotalThicknessMeters.size() &&
                                             columns.crustalTotalThicknessMeters[columnIndex] > 0.0)
                                                ? columns.crustalTotalThicknessMeters[columnIndex]
                                                : bulk.totalThicknessMeters;
    const double crustThicknessMeters = std::max(1.0, stratifiedCrustThickness);

    const double emissivity = basaltFraction * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                              felsicFraction * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity +
                              ironFraction * thermodynamics::ironEquationOfState.surfaceThermalEmissivity;
    const double waterDepthMeters =
        areaSquareMeters > 0.0 ? (columns.waterMassKilograms[columnIndex] /
                                  (areaSquareMeters * planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                               : 0.0;
    const double vegetationCarbonDensity =
        columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(columns, columnIndex);
    const double bareBondAlbedo = columnHydrosphere::computeColumnSurfaceBondAlbedo(
        basaltFraction, felsicFraction, ironFraction, waterDepthMeters, columns.surfaceIceFraction[columnIndex],
        columns.surfaceTemperatureKelvin[columnIndex], terrestrialSnowCoverFraction, vegetationCarbonDensity);
    const double effectiveRadiativeEmissivity = computeColumnEffectiveRadiativeEmissivity(
        emissivity, atmosphericInfraredOpticalDepth, localGreenhouseBlanketingFactor, atmosphereActive);
    const double absorbedSolarFlux = computeColumnAbsorbedSolarFluxWattsPerSquareMeter(
        substep.solarConstantWattsPerSquareMeter, rawLatitudeFactor, bareBondAlbedo, atmosphericShortwaveAlbedo,
        meanBareBondAlbedo, globalEffectiveBondAlbedo, atmosphereActive);
    const double crustConductivity =
        basaltFraction * thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin +
        felsicFraction * thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin +
        ironFraction * thermodynamics::ironEquationOfState.thermalConductivityWattsPerMeterKelvin;

    // Exact depleted-mantle silicate radiogenic mass balance (Lyubetskaya & Korenaga 2007; docs/credits.md):
    // crustal radiogenic enrichment is withdrawn strictly from the column's BSE silicate inventory (zero creation).
    const double totalSilicateRadiogenic = totalSilicateMass * substep.bulkSilicateRadiogenicJoulesPerKilogram;
    const double rawCrustRadiogenic =
        basaltMass * substep.basaltRadiogenicJoulesPerKilogram + felsicMass * substep.felsicRadiogenicJoulesPerKilogram;
    const double radiogenicCrust = std::min(rawCrustRadiogenic, totalSilicateRadiogenic);
    const double radiogenicMantle = std::max(0.0, totalSilicateRadiogenic - radiogenicCrust);

    // Unified total thermal lithosphere lid H_L (ColumnLithosphereGeometry.hpp; no H_L + H_keel stacking): mature
    // cratonic keels stabilize a thicker equilibrium H_L up to 250 km so 1D conduction, isostasy, GPE, flexure, and
    // spreading share one exact thermal lid thickness.
    const auto lithosphereGeometry = planetColumns::computeColumnLithosphereGeometryForCrustThickness(
        columns, columnIndex, stratifiedCrustThickness);
    const double thermalConductionLidMeters = std::max(lithosphereGeometry.thermalLithosphereThicknessMeters,
                                                       planetColumns::minimumLithosphereThicknessMeters);
    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    const double crustalUpperHalfThermalResistance =
        columnIndex < columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;

    const ImplicitTwoNodeParameters solverParameters{
        .areaSquareMeters = areaSquareMeters,
        .coreBoundaryAreaSquareMeters = columnCoreBoundaryAreaSquareMeters,
        .coreBoundaryLayerThicknessMeters = coreBoundaryLayerThicknessMeters,
        .durationSeconds = substep.durationSeconds,
        .mantleMassKilograms = mantleMass,
        .crustMassKilograms = bulk.totalMassKilograms,
        .felsicMassFraction = felsicFraction,
        .ironMassFraction = ironFraction,
        .crustThicknessMeters = crustThicknessMeters,
        .lithosphereThicknessMeters = thermalConductionLidMeters,
        .crustConductivityWattsPerMeterKelvin = crustConductivity,
        .crustalThermalResistanceSquareMeterKelvinPerWatt = crustalThermalResistance,
        .crustalUpperHalfThermalResistanceSquareMeterKelvinPerWatt = crustalUpperHalfThermalResistance,
        .emissivity = emissivity,
        .effectiveRadiativeEmissivity = effectiveRadiativeEmissivity,
        .absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux,
        .lateralHeatFluxWattsPerSquareMeter = lateralHeatFluxWattsPerSquareMeter,
        .coreTemperatureKelvin = coreTemperatureKelvin,
        .surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared,
        .mantleDepthMeters = mantleDepthMeters,
        .mantleRadiogenicEnergyJoules = radiogenicMantle,
        .crustRadiogenicEnergyJoules = radiogenicCrust,
    };
    const ImplicitTwoNodeResult solved = solveImplicitTwoNodeThermalStep(
        columns.mantleInternalEnergyJoules[columnIndex], columns.crustInternalEnergyJoules[columnIndex],
        columns.surfaceLiquidFraction[columnIndex], solverParameters);

    columns.mantleInternalEnergyJoules[columnIndex] = solved.mantleEnergyJoules;
    columns.mantleTemperatureKelvin[columnIndex] = solved.mantleTemperatureKelvin;
    columns.crustInternalEnergyJoules[columnIndex] = solved.crustEnergyJoules;
    columns.crustTemperatureKelvin[columnIndex] = solved.crustTemperatureKelvin;
    columns.surfaceTemperatureKelvin[columnIndex] = solved.skinTemperatureKelvin;
    columns.surfaceLiquidFraction[columnIndex] = solved.liquidFraction;
    const double inverseAreaDuration = 1.0 / (areaSquareMeters * substep.durationSeconds);
    columns.surfaceHeatFluxWattsPerSquareMeter[columnIndex] =
        (solved.radiatedEnergyJoules - solved.solarEnergyJoules - solved.lateralHeatEnergyJoules) * inverseAreaDuration;
    columns.basalHeatFluxWattsPerSquareMeter[columnIndex] = solved.mantleToCrustEnergyJoules * inverseAreaDuration;

    const double crustMeltMobility = solved.endMeltMobility;
    const ColumnLithosphereThermalUpdate lithosphereUpdate = advanceColumnLithosphereAndKeelSmooth(
        columns.lithosphereThicknessMeters[columnIndex], columns.cratonicKeelThicknessMeters[columnIndex],
        stratifiedCrustThickness, solved.mantleTemperatureKelvin, solved.liquidFraction, solved.endMantleLiquidFraction,
        substep.durationSeconds);
    columns.lithosphereThicknessMeters[columnIndex] = lithosphereUpdate.lithosphereThicknessMeters;
    columns.cratonicKeelThicknessMeters[columnIndex] = lithosphereUpdate.cratonicKeelThicknessMeters;

    // Exact phi_1 exponential integrator for dA/dt = (1 - m) - (m / tau) * A so crust age stays strictly dt-invariant
    // across partial-melt mobility regimes while collapsing smoothly to A += dt (solid) and A *= exp(-dt/tau) (molten).
    const double erosionRatePerSecond = crustMeltMobility / moltenLithosphereErosionTimescaleSeconds;
    const double erosionOpticalDepth = erosionRatePerSecond * substep.durationSeconds;
    const double ageRetention = std::exp(-erosionOpticalDepth);
    const double ageIncrement =
        erosionOpticalDepth <= 1.0e-8
            ? ((1.0 - crustMeltMobility) * substep.durationSeconds * (1.0 - 0.5 * erosionOpticalDepth))
            : ((1.0 - crustMeltMobility) * ((1.0 - ageRetention) / erosionRatePerSecond));
    columns.crustAgeSeconds[columnIndex] = columns.crustAgeSeconds[columnIndex] * ageRetention + ageIncrement;

    const double postSubstepBareBondAlbedo = columnHydrosphere::computeColumnSurfaceBondAlbedo(
        basaltFraction, felsicFraction, ironFraction, waterDepthMeters, columns.surfaceIceFraction[columnIndex],
        solved.skinTemperatureKelvin, terrestrialSnowCoverFraction, vegetationCarbonDensity);

    return ColumnThermalTotals{
        .radiatedEnergyJoules = solved.radiatedEnergyJoules,
        .solarInputEnergyJoules = solved.solarEnergyJoules,
        .radiogenicHeatJoules = radiogenicMantle + radiogenicCrust,
        .coreHeatExtractedJoules = solved.coreHeatExtractedJoules,
        .weightedSurfaceTemperature = solidAngle * solved.skinTemperatureKelvin,
        .weightedBareBondAlbedo = solidAngle * rawLatitudeFactor * postSubstepBareBondAlbedo,
        .weightedLiquidFraction = solidAngle * solved.liquidFraction,
        .minimumSurfaceTemperatureKelvin = solved.skinTemperatureKelvin,
    };
}

} // namespace derivean::simulation::columnThermal::detail
