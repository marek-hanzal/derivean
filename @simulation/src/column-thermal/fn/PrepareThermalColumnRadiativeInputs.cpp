#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/fn/RadiogenicHeat.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>

namespace derivean::simulation::columnThermal::detail {
namespace {

constexpr double initialThinSolidLidThermalSubstepSeconds = 2.0e3 * chronology::secondsPerJulianYear;
constexpr double maximumActiveFluidLidThermalSubstepSeconds = 5.0 * chronology::secondsPerJulianYear;
constexpr double fluidLidThermalGrowthRatio = 1.25;
constexpr double solidThinLidSteamThermalGrowthRatio = 1.50;
constexpr double hotAtmosphericSkinThresholdTemperatureKelvin = 2000.0;
constexpr double hotAtmosphericSilicateVaporPressureThresholdPascals = 100.0;

} // namespace

ThermalSubstepForcing buildSingleThermalSubstepForcing(double substepBeginSeconds, double substepDurationSeconds,
                                                       double presentSolarConstantWattsPerSquareMeter) noexcept {
    return ThermalSubstepForcing{
        .beginSeconds = substepBeginSeconds,
        .endSeconds = substepBeginSeconds + substepDurationSeconds,
        .durationSeconds = substepDurationSeconds,
        .bulkSilicateRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyOverDurationJoulesPerKilogram(
            thermodynamics::forsteriteEquationOfState.radiogenicIsotopes,
            thermodynamics::forsteriteEquationOfState.radiogenicReferenceAgeSeconds, substepBeginSeconds,
            substepDurationSeconds),
        .basaltRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyOverDurationJoulesPerKilogram(
            thermodynamics::basaltEquationOfState.radiogenicIsotopes,
            thermodynamics::basaltEquationOfState.radiogenicReferenceAgeSeconds, substepBeginSeconds,
            substepDurationSeconds),
        .felsicRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyOverDurationJoulesPerKilogram(
            thermodynamics::felsicEquationOfState.radiogenicIsotopes,
            thermodynamics::felsicEquationOfState.radiogenicReferenceAgeSeconds, substepBeginSeconds,
            substepDurationSeconds),
        .solarConstantWattsPerSquareMeter = solarConstantAtElapsedSeconds(
            presentSolarConstantWattsPerSquareMeter, substepBeginSeconds + 0.5 * substepDurationSeconds),
    };
}

std::vector<ThermalSubstepForcing> buildThermalSubstepForcings(double beginSeconds, double durationSeconds,
                                                               double presentSolarConstantWattsPerSquareMeter,
                                                               bool needsThinLidResolution, bool hasActiveFluidLidMelt,
                                                               double initialGreenhouseBlanketingFactor) {
    // Under a thick greenhouse blanket (G > 1), fluid-lid radiative cooling timescale lengthens proportionally to G.
    // In vacuum (G == 1), fluid-lid step caps remain unchanged. Using one unified geometric schedule eliminates the
    // step-count discontinuity that previously occurred at duration == 1,000 yr.
    const double effectiveInitialFluidLidStep =
        maximumActiveFluidLidThermalSubstepSeconds * std::clamp(initialGreenhouseBlanketingFactor, 1.0, 1000.0);

    std::vector<double> durations;
    if (hasActiveFluidLidMelt || needsThinLidResolution) {
        double remainingSeconds = durationSeconds;
        double candidateStepSeconds =
            hasActiveFluidLidMelt ? effectiveInitialFluidLidStep : initialThinSolidLidThermalSubstepSeconds;
        const double growthRatio =
            hasActiveFluidLidMelt ? fluidLidThermalGrowthRatio : solidThinLidSteamThermalGrowthRatio;
        while (remainingSeconds > 0.0 && candidateStepSeconds < maximumSolidThermalSubstepSeconds) {
            if (remainingSeconds <= candidateStepSeconds * 1.5) {
                durations.push_back(remainingSeconds);
                remainingSeconds = 0.0;
                break;
            }
            durations.push_back(candidateStepSeconds);
            remainingSeconds -= candidateStepSeconds;
            candidateStepSeconds *= growthRatio;
        }
        if (remainingSeconds > 0.0) {
            const std::uint32_t tailCount = std::max<std::uint32_t>(
                1U, static_cast<std::uint32_t>(std::ceil(remainingSeconds / maximumSolidThermalSubstepSeconds)));
            const double tailDuration = remainingSeconds / static_cast<double>(tailCount);
            durations.insert(durations.end(), tailCount, tailDuration);
        }
    } else {
        const std::uint32_t uniformCount = std::max<std::uint32_t>(
            1U, static_cast<std::uint32_t>(std::ceil(durationSeconds / maximumSolidThermalSubstepSeconds)));
        durations.assign(uniformCount, durationSeconds / static_cast<double>(uniformCount));
    }

    std::vector<ThermalSubstepForcing> substeps(durations.size());
    double elapsedOffsetSeconds = 0.0;
    for (std::size_t index = 0U; index < durations.size(); ++index) {
        const double substepDuration = durations[index];
        const double substepBegin = beginSeconds + elapsedOffsetSeconds;
        elapsedOffsetSeconds += substepDuration;
        substeps[index] =
            buildSingleThermalSubstepForcing(substepBegin, substepDuration, presentSolarConstantWattsPerSquareMeter);
    }
    return substeps;
}

ThermalEvolutionContext prepareThermalColumnRadiativeInputs(const planetColumns::PlanetColumns& columns,
                                                            double beginSeconds, double durationSeconds,
                                                            std::vector<double>& latitudeFactorsOutput,
                                                            core::WorkQueue* workQueue,
                                                            columnClimate::StepClimateTransferCache* stepClimateCache) {
    const auto& grid = *columns.grid;
    const std::uint32_t count = columns.columnCount();
    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    computeNormalizedLatitudeInsolationFactors(grid, columns.parameters.uniformInsolationControl,
                                               latitudeFactorsOutput);

    // Fused pre-scan: count thin-lid / fluid-lid columns and compute initial global solid-angle mean temperature and
    // composition-weighted bare Bond albedo.
    std::uint32_t thinLidColumnCount = 0U;
    std::uint32_t activeFluidLidColumnCount = 0U;
    bool hasAnyMoltenSurfaceColumn = false;
    double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
    double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
    world::CompensatedSum totalSolidAngleSum{};
    world::CompensatedSum totalMantleMassSum{};
    world::CompensatedSum totalBasaltMassSum{};
    world::CompensatedSum totalFelsicMassSum{};
    world::CompensatedSum totalInsolationSolidAngleSum{};
    world::CompensatedSum spatialSurfaceWaterMassSum{};
    world::CompensatedSum initialWeightedSurfaceTemperatureSum{};
    world::CompensatedSum initialWeightedLiquidFractionSum{};
    world::CompensatedSum weightedBareBondAlbedoSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double liquidFraction = columns.surfaceLiquidFraction[columnIndex];
        const double lithosphereMeters = columns.lithosphereThicknessMeters[columnIndex];
        const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
        minimumSurfaceTemperature = std::min(minimumSurfaceTemperature, surfaceTemperature);
        maximumSurfaceTemperature = std::max(maximumSurfaceTemperature, surfaceTemperature);
        // Restrict thin-lid and 5 yr magma-ocean geometric ramps strictly to surface-accessible molten or thin lids
        // (never cool ocean/continental planets carrying deep lower-crustal partial melt beneath a thick solid lid).
        if (lithosphereMeters < 2000.0 ||
            planetColumns::hasSurfaceAccessiblePercolatingMelt(surfaceTemperature, liquidFraction, lithosphereMeters)) {
            ++thinLidColumnCount;
        }
        const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
            surfaceTemperature, liquidFraction, lithosphereMeters);
        if (surfaceAccessibleLiquidFraction > 0.0 ||
            surfaceTemperature > planetColumns::basaltSolidusTemperatureKelvin) {
            hasAnyMoltenSurfaceColumn = true;
        }
        if (planetColumns::hasSurfaceAccessibleFluidLidMelt(surfaceTemperature, liquidFraction, lithosphereMeters)) {
            ++activeFluidLidColumnCount;
        }
        const double columnBareAlbedo = columnHydrosphere::computeColumnSurfaceBondAlbedoAtIndex(columns, columnIndex);
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        const double insolationWeight =
            solidAngle * (latitudeFactorsOutput.empty() ? 1.0 : latitudeFactorsOutput[columnIndex]);
        world::accumulate(totalSolidAngleSum, solidAngle);
        world::accumulate(totalMantleMassSum, std::max(0.0, columns.mantleMassKilograms[columnIndex]));
        world::accumulate(totalBasaltMassSum, std::max(0.0, columns.basaltMassKilograms[columnIndex]));
        world::accumulate(totalFelsicMassSum, std::max(0.0, columns.felsicMassKilograms[columnIndex]));
        world::accumulate(totalInsolationSolidAngleSum, insolationWeight);
        if (columns.waterMassKilograms[columnIndex] > 0.0) {
            world::accumulate(spatialSurfaceWaterMassSum, columns.waterMassKilograms[columnIndex]);
        }
        world::accumulate(initialWeightedSurfaceTemperatureSum, solidAngle * surfaceTemperature);
        world::accumulate(initialWeightedLiquidFractionSum, solidAngle * liquidFraction);
        world::accumulate(weightedBareBondAlbedoSum, insolationWeight * columnBareAlbedo);
    }

    const double totalSolidAngle = std::max(world::combined(totalSolidAngleSum), 1.0e-12);
    const double totalInsolationSolidAngle = std::max(world::combined(totalInsolationSolidAngleSum), 1.0e-12);
    const double totalSpatialSurfaceWaterMass = world::combined(spatialSurfaceWaterMassSum);
    const double initialMeanSurfaceTemperature =
        world::combined(initialWeightedSurfaceTemperatureSum) / totalSolidAngle;
    const double initialMeanLiquidFraction = world::combined(initialWeightedLiquidFractionSum) / totalSolidAngle;
    const double meanBareBondAlbedo =
        std::clamp(world::combined(weightedBareBondAlbedoSum) / totalInsolationSolidAngle, 0.0, 0.95);
    double initialGreenhouseBlanketing = 1.0;
    double initialEffectiveBondAlbedo = meanBareBondAlbedo;
    if (atmosphereActive) {
        const auto initialRadiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
            columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared, initialMeanSurfaceTemperature,
            meanBareBondAlbedo, totalSpatialSurfaceWaterMass);
        initialGreenhouseBlanketing = initialRadiative.greenhouseBlanketingFactor;
        initialEffectiveBondAlbedo = initialRadiative.effectiveBondAlbedo;
    }

    const double initialBlackbodyFlux = 0.94 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                        initialMeanSurfaceTemperature * initialMeanSurfaceTemperature *
                                        initialMeanSurfaceTemperature * initialMeanSurfaceTemperature;
    const double initialAbsorbedSolarFlux =
        0.25 * solarConstantAtElapsedSeconds(columns.parameters.presentSolarConstantWattsPerSquareMeter, beginSeconds) *
        (1.0 - initialEffectiveBondAlbedo);
    const double initialNetRadiativeFlux =
        (initialBlackbodyFlux / std::max(initialGreenhouseBlanketing, 1.0)) - initialAbsorbedSolarFlux;
    const bool hasActiveFluidLidMelt = (activeFluidLidColumnCount * 100U >= count);
    const bool needsSteamCondensationResolution =
        atmosphereActive && initialMeanSurfaceTemperature > postSolidificationSteamResolutionTemperatureKelvin &&
        durationSeconds > initialThinSolidLidThermalSubstepSeconds && std::abs(initialNetRadiativeFlux) > 15.0;

    const bool hasHotAtmosphericMagmaSkin =
        atmosphereActive &&
        (columns.atmosphere.silicateVaporPartialPressurePascals > hotAtmosphericSilicateVaporPressureThresholdPascals ||
         (initialMeanSurfaceTemperature > hotAtmosphericSkinThresholdTemperatureKelvin &&
          initialNetRadiativeFlux > 1.0e4));
    const bool climateCirculationEligible =
        atmosphereActive && !columns.parameters.uniformInsolationControl && !hasActiveFluidLidMelt &&
        !hasHotAtmosphericMagmaSkin &&
        initialMeanSurfaceTemperature <= columnClimate::climateBalanceMoltenOrHotSurfaceThresholdKelvin;

    ThermalEvolutionContext context{
        .atmosphereActive = atmosphereActive,
        .totalSolidAngle = totalSolidAngle,
        .totalMantleMassKilograms = world::combined(totalMantleMassSum),
        .totalBasaltMassKilograms = world::combined(totalBasaltMassSum),
        .totalFelsicMassKilograms = world::combined(totalFelsicMassSum),
        .totalSpatialSurfaceWaterMassKilograms = totalSpatialSurfaceWaterMass,
        .meanBareBondAlbedo = meanBareBondAlbedo,
        .currentMeanSurfaceTemperatureKelvin = initialMeanSurfaceTemperature,
        .currentMinimumSurfaceTemperatureKelvin = minimumSurfaceTemperature,
        .currentMeanLiquidFraction = initialMeanLiquidFraction,
        .initialGreenhouseBlanketingFactor = initialGreenhouseBlanketing,
        .hasAnyMoltenSurfaceColumn = hasAnyMoltenSurfaceColumn,
        .hasActiveFluidLidMelt = hasActiveFluidLidMelt,
        .needsThinLidResolution = (thinLidColumnCount * 100U >= count) || needsSteamCondensationResolution,
        .hasHotAtmosphericMagmaSkin = hasHotAtmosphericMagmaSkin,
        .needsCirculationContrastRefresh =
            climateCirculationEligible && ((maximumSurfaceTemperature - minimumSurfaceTemperature) < 2.0),
        .coreAreaSquareMeters = 4.0 * std::numbers::pi * columns.core.radiusMeters * columns.core.radiusMeters,
        .coreBoundaryLayerThicknessMeters = std::min(referenceCoreMantleBoundaryLayerThicknessMeters,
                                                     std::max(1000.0, 0.5 * columns.core.radiusMeters)),
        .mantleDepthMeters = std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters),
        .coreHeatCapacityJoulesPerKelvin =
            columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin,
    };
    if (climateCirculationEligible) {
        populateThermalClimateCirculationFields(columns, beginSeconds + 0.5 * durationSeconds, context, workQueue,
                                                stepClimateCache);
    }
    return context;
}

} // namespace derivean::simulation::columnThermal::detail
