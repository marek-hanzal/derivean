#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnThermal::detail {

ColumnThermalTotals evolveSingleThermalColumnSubstep(
    planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double totalSolidAngle,
    double coreAreaSquareMeters, double coreBoundaryLayerThicknessMeters, double mantleDepthMeters,
    double coreTemperatureKelvin, double rawLatitudeFactor, double greenhouseBlanketingFactor,
    double atmosphericInfraredOpticalDepth, double atmosphericShortwaveAlbedo, double meanBareBondAlbedo,
    double globalEffectiveBondAlbedo, double meridionalHeatTransportFactor, bool atmosphereActive,
    const ThermalSubstepForcing& substep) noexcept {
    const auto& grid = *columns.grid;
    const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
    const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
    const double solidAngleFraction = solidAngle / totalSolidAngle;
    const double columnCoreBoundaryAreaSquareMeters = coreAreaSquareMeters * solidAngleFraction;

    const double mantleMass = columns.mantleMassKilograms[columnIndex];
    const double basaltMass = columns.basaltMassKilograms[columnIndex];
    const double felsicMass = columns.felsicMassKilograms[columnIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
    const double silicateCrustMass = basaltMass + felsicMass;
    const double crustMass = silicateCrustMass + surfaceIronMass;
    const double totalSilicateMass = mantleMass + silicateCrustMass;
    const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
    const double ironFraction = crustMass > 0.0 ? std::clamp(surfaceIronMass / crustMass, 0.0, 1.0) : 0.0;
    const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
    const double crustThicknessMeters = std::max(
        1.0, (basaltMass / (planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * areaSquareMeters)) +
                 (felsicMass / (planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * areaSquareMeters)) +
                 (surfaceIronMass / (planetColumns::referenceIronDensityKilogramsPerCubicMeter * areaSquareMeters)));

    const double emissivity = basaltFraction * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                              felsicFraction * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity +
                              ironFraction * thermodynamics::ironEquationOfState.surfaceThermalEmissivity;
    const double waterDepthMeters =
        areaSquareMeters > 0.0 ? (columns.waterMassKilograms[columnIndex] /
                                  (areaSquareMeters * planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                               : 0.0;
    const double bareBondAlbedo = columnHydrosphere::computeColumnSurfaceBondAlbedo(
        basaltFraction, felsicFraction, ironFraction, waterDepthMeters, columns.surfaceIceFraction[columnIndex],
        columns.surfaceTemperatureKelvin[columnIndex]);
    const double localShortwaveAbsorption =
        atmosphereActive ? ((1.0 - bareBondAlbedo) * (1.0 - atmosphericShortwaveAlbedo)) : (1.0 - bareBondAlbedo);
    const double globalUnclampedAbsorption = atmosphereActive
                                                 ? ((1.0 - meanBareBondAlbedo) * (1.0 - atmosphericShortwaveAlbedo))
                                                 : (1.0 - meanBareBondAlbedo);
    const double meanAbsorbedFraction =
        atmosphereActive ? std::max(0.0, 1.0 - globalEffectiveBondAlbedo) : std::max(0.0, 1.0 - meanBareBondAlbedo);
    // Keep local-to-global shortwave absorption algebraically linear even when the global effective albedo cap binds,
    // so spherical-mean localAbsorbedFraction == meanAbsorbedFraction to float64 precision for all M in [0, 1].
    const double globalClampScale = (atmosphereActive && globalUnclampedAbsorption > 1.0e-12)
                                        ? (meanAbsorbedFraction / globalUnclampedAbsorption)
                                        : 1.0;
    // Taper surface emissivity influence cleanly toward the atmospheric photosphere reference (0.94) as IR optical
    // depth grows so felsic (0.90) or metallic iron (0.35) rock does not leak through an optically thick photosphere.
    const double surfaceInfraredTransmission =
        atmosphereActive ? std::exp(-std::min(std::max(atmosphericInfraredOpticalDepth, 0.0), 80.0)) : 1.0;
    const double radiatingEmissivity =
        emissivity * surfaceInfraredTransmission +
        columnAtmosphere::atmosphericPhotosphereReferenceEmissivity * (1.0 - surfaceInfraredTransmission);
    const double effectiveRadiativeEmissivity =
        atmosphereActive ? std::max(1.0e-5, radiatingEmissivity / std::max(greenhouseBlanketingFactor, 1.0))
                         : emissivity;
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

    // Conservative North (1975) meridional atmospheric heat transport relaxes local absorbed solar flux linearly toward
    // the exact insolation-weighted global mean (1 - A_Bond) by transport fraction M in [0, 1] (0 in vacuum -> pure
    // local insolation; ~0.43 on 1-bar Earth; ~0.97 on 90-bar super-rotating Venus), conserving global solar power to
    // machine precision without any non-conservative floor clamp.
    const double localAbsorbedFraction = localShortwaveAbsorption * globalClampScale * rawLatitudeFactor;
    const double clampedMeridionalTransport = std::clamp(meridionalHeatTransportFactor, 0.0, 1.0);
    const double effectiveAbsorbedFraction =
        (atmosphereActive && !columns.parameters.uniformInsolationControl && clampedMeridionalTransport > 0.0)
            ? (meanAbsorbedFraction +
               (1.0 - clampedMeridionalTransport) * (localAbsorbedFraction - meanAbsorbedFraction))
            : localAbsorbedFraction;
    const double absorbedSolarFlux = 0.25 * substep.solarConstantWattsPerSquareMeter * effectiveAbsorbedFraction;

    // Jordan (1978) / Jaupart & Mareschal (2003) cratonic tectosphere thermal lid (H_L + H_keel, consistent with
    // EffectiveElasticThickness.hpp and SpreadLowerCrust.hpp): thick depleted harzburgite roots insulate sub-cratonic
    // mantle while shallow crustal radiogenic heat conducts freely to the radiating surface.
    const double thermalConductionLidMeters =
        columns.lithosphereThicknessMeters[columnIndex] + columns.cratonicKeelThicknessMeters[columnIndex];

    const ImplicitTwoNodeParameters solverParameters{
        .areaSquareMeters = areaSquareMeters,
        .coreBoundaryAreaSquareMeters = columnCoreBoundaryAreaSquareMeters,
        .coreBoundaryLayerThicknessMeters = coreBoundaryLayerThicknessMeters,
        .durationSeconds = substep.durationSeconds,
        .mantleMassKilograms = mantleMass,
        .crustMassKilograms = crustMass,
        .felsicMassFraction = felsicFraction,
        .ironMassFraction = ironFraction,
        .crustThicknessMeters = crustThicknessMeters,
        .lithosphereThicknessMeters = thermalConductionLidMeters,
        .crustConductivityWattsPerMeterKelvin = crustConductivity,
        .emissivity = emissivity,
        .effectiveRadiativeEmissivity = effectiveRadiativeEmissivity,
        .absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux,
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
        (solved.radiatedEnergyJoules - solved.solarEnergyJoules) * inverseAreaDuration;
    columns.basalHeatFluxWattsPerSquareMeter[columnIndex] = solved.mantleToCrustEnergyJoules * inverseAreaDuration;

    const double mobility = solved.endMeltMobility;
    const double equilibriumThickness = computeEquilibriumLithosphereThicknessMeters(solved.mantleTemperatureKelvin);
    columns.lithosphereThicknessMeters[columnIndex] = advanceLithosphereThicknessMetersSmoothWithMobility(
        columns.lithosphereThicknessMeters[columnIndex], equilibriumThickness, mobility, substep.durationSeconds);

    // Exact phi_1 exponential integrator for dA/dt = (1 - m) - (m / tau) * A so crust age stays strictly dt-invariant
    // across partial-melt mobility regimes while collapsing smoothly to A += dt (solid) and A *= exp(-dt/tau) (molten).
    const double erosionRatePerSecond = mobility / moltenLithosphereErosionTimescaleSeconds;
    const double erosionOpticalDepth = erosionRatePerSecond * substep.durationSeconds;
    const double ageRetention = std::exp(-erosionOpticalDepth);
    const double ageIncrement = erosionOpticalDepth <= 1.0e-8
                                    ? ((1.0 - mobility) * substep.durationSeconds * (1.0 - 0.5 * erosionOpticalDepth))
                                    : ((1.0 - mobility) * ((1.0 - ageRetention) / erosionRatePerSecond));
    columns.crustAgeSeconds[columnIndex] = columns.crustAgeSeconds[columnIndex] * ageRetention + ageIncrement;

    if (solved.liquidFraction <= planetColumns::crustMeltPercolationThreshold) {
        if (columns.solidificationTimeSeconds[columnIndex] < 0.0) {
            columns.solidificationTimeSeconds[columnIndex] = substep.endSeconds;
        }
    } else if (mobility > 0.90) {
        columns.solidificationTimeSeconds[columnIndex] = -1.0;
    }

    const double postSubstepBareBondAlbedo = columnHydrosphere::computeColumnSurfaceBondAlbedo(
        basaltFraction, felsicFraction, ironFraction, waterDepthMeters, columns.surfaceIceFraction[columnIndex],
        solved.skinTemperatureKelvin);

    return ColumnThermalTotals{
        .radiatedEnergyJoules = solved.radiatedEnergyJoules,
        .solarInputEnergyJoules = solved.solarEnergyJoules,
        .radiogenicHeatJoules = radiogenicMantle + radiogenicCrust,
        .coreHeatExtractedJoules = solved.coreHeatExtractedJoules,
        .weightedSurfaceTemperature = solidAngle * solved.skinTemperatureKelvin,
        .weightedBareBondAlbedo = solidAngle * rawLatitudeFactor * postSubstepBareBondAlbedo,
    };
}

} // namespace derivean::simulation::columnThermal::detail
