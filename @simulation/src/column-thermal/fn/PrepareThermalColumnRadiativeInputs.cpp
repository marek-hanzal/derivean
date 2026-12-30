#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/fn/RadiogenicHeat.hpp"
#include "column-thermal/fn/ResetThermalEvolutionContext.hpp"
#include "column-thermal/fn/ThermalRadiativePreScan.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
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

    std::vector<ThermalSubstepForcing> substeps;
    double elapsedOffsetSeconds = 0.0;
    const auto appendSubstep = [&](double substepDuration) {
        const double substepBegin = beginSeconds + elapsedOffsetSeconds;
        elapsedOffsetSeconds += substepDuration;
        substeps.push_back(
            buildSingleThermalSubstepForcing(substepBegin, substepDuration, presentSolarConstantWattsPerSquareMeter));
    };

    if (hasActiveFluidLidMelt || needsThinLidResolution) {
        substeps.reserve(48U);
        double remainingSeconds = durationSeconds;
        double candidateStepSeconds =
            hasActiveFluidLidMelt ? effectiveInitialFluidLidStep : initialThinSolidLidThermalSubstepSeconds;
        const double growthRatio =
            hasActiveFluidLidMelt ? fluidLidThermalGrowthRatio : solidThinLidSteamThermalGrowthRatio;
        while (remainingSeconds > 0.0 && candidateStepSeconds < maximumSolidThermalSubstepSeconds) {
            if (remainingSeconds <= candidateStepSeconds * 1.5) {
                appendSubstep(remainingSeconds);
                remainingSeconds = 0.0;
                break;
            }
            appendSubstep(candidateStepSeconds);
            remainingSeconds -= candidateStepSeconds;
            candidateStepSeconds *= growthRatio;
        }
        if (remainingSeconds > 0.0) {
            const std::uint32_t tailCount = std::max<std::uint32_t>(
                1U, static_cast<std::uint32_t>(std::ceil(remainingSeconds / maximumSolidThermalSubstepSeconds)));
            const double tailDuration = remainingSeconds / static_cast<double>(tailCount);
            substeps.reserve(substeps.size() + tailCount);
            for (std::uint32_t tailIndex = 0U; tailIndex < tailCount; ++tailIndex) {
                appendSubstep(tailDuration);
            }
        }
    } else {
        const std::uint32_t uniformCount = std::max<std::uint32_t>(
            1U, static_cast<std::uint32_t>(std::ceil(durationSeconds / maximumSolidThermalSubstepSeconds)));
        const double uniformDuration = durationSeconds / static_cast<double>(uniformCount);
        substeps.reserve(uniformCount);
        for (std::uint32_t substepIndex = 0U; substepIndex < uniformCount; ++substepIndex) {
            appendSubstep(uniformDuration);
        }
    }
    return substeps;
}

void prepareThermalColumnRadiativeInputsInto(const planetColumns::PlanetColumns& columns, double beginSeconds,
                                             double durationSeconds, std::vector<double>& latitudeFactorsOutput,
                                             ThermalEvolutionContext& context, core::WorkQueue* workQueue,
                                             columnClimate::StepClimateTransferCache* stepClimateCache) {
    resetThermalEvolutionContextForCall(context);
    const auto& grid = *columns.grid;
    const std::uint32_t count = columns.columnCount();
    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    computeNormalizedLatitudeInsolationFactors(grid, columns.parameters.uniformInsolationControl,
                                               latitudeFactorsOutput);

    // Parallel deterministic fused pre-scan (1T == NT): count thin-lid / fluid-lid columns and compute initial global
    // solid-angle mean temperature and composition-weighted bare Bond albedo.
    const ThermalColumnRadiativePreScan preScan =
        scanThermalColumnRadiativeInputsDeterministic(columns, latitudeFactorsOutput, workQueue);

    const double totalSolidAngle = std::max(preScan.totalSolidAngle, 1.0e-12);
    const double totalInsolationSolidAngle = std::max(preScan.totalInsolationSolidAngle, 1.0e-12);
    const double totalSpatialSurfaceWaterMass = preScan.totalSpatialSurfaceWaterMassKilograms;
    const double initialMeanSurfaceTemperature = preScan.initialWeightedSurfaceTemperature / totalSolidAngle;
    const double initialMeanLiquidFraction = preScan.initialWeightedLiquidFraction / totalSolidAngle;
    const double meanBareBondAlbedo = std::clamp(preScan.weightedBareBondAlbedo / totalInsolationSolidAngle, 0.0, 0.95);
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
    const bool hasActiveFluidLidMelt = (preScan.activeFluidLidColumnCount * 100U >= count);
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

    context.atmosphereActive = atmosphereActive;
    context.totalSolidAngle = totalSolidAngle;
    context.totalMantleMassKilograms = preScan.totalMantleMassKilograms;
    context.totalBasaltMassKilograms = preScan.totalBasaltMassKilograms;
    context.totalFelsicMassKilograms = preScan.totalFelsicMassKilograms;
    context.totalSpatialSurfaceWaterMassKilograms = totalSpatialSurfaceWaterMass;
    context.meanBareBondAlbedo = meanBareBondAlbedo;
    context.currentMeanSurfaceTemperatureKelvin = initialMeanSurfaceTemperature;
    context.currentMinimumSurfaceTemperatureKelvin = preScan.minimumSurfaceTemperatureKelvin;
    context.currentMeanLiquidFraction = initialMeanLiquidFraction;
    context.initialGreenhouseBlanketingFactor = initialGreenhouseBlanketing;
    context.hasAnyMoltenSurfaceColumn = (preScan.hasAnyMoltenSurfaceColumn != 0U);
    context.hasActiveFluidLidMelt = hasActiveFluidLidMelt;
    context.needsThinLidResolution = (preScan.thinLidColumnCount * 100U >= count) || needsSteamCondensationResolution;
    context.hasHotAtmosphericMagmaSkin = hasHotAtmosphericMagmaSkin;
    context.needsCirculationContrastRefresh =
        climateCirculationEligible &&
        ((preScan.maximumSurfaceTemperatureKelvin - preScan.minimumSurfaceTemperatureKelvin) < 2.0);
    context.coreAreaSquareMeters = 4.0 * std::numbers::pi * columns.core.radiusMeters * columns.core.radiusMeters;
    context.coreBoundaryLayerThicknessMeters =
        std::min(referenceCoreMantleBoundaryLayerThicknessMeters, std::max(1000.0, 0.5 * columns.core.radiusMeters));
    context.mantleDepthMeters = std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);
    const double adiabatExponent =
        std::clamp(planetColumns::mantleAdiabatCompressionReductionFactor *
                       planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                       std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0) *
                       context.mantleDepthMeters / planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
                   0.0, 2.5);
    context.lowerMantleAdiabatMultiplier = std::exp(adiabatExponent);
    const auto& mantlePhase = planetColumns::upperMantlePhaseProperties();
    context.basaltTurbulentConvectiveBasePrefactor = computeTurbulentMagmaConvectiveBasePrefactor(
        thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin,
        planetColumns::referenceBasaltDensityKilogramsPerCubicMeter,
        planetColumns::basaltSpecificHeatCapacityJoulesPerKilogramKelvin,
        planetColumns::mantleThermalExpansionCoefficientPerKelvin,
        columns.parameters.surfaceGravityMetersPerSecondSquared);
    context.mantleTurbulentConvectiveBasePrefactor = computeTurbulentMagmaConvectiveBasePrefactor(
        planetColumns::mantleThermalConductivityWattsPerMeterKelvin,
        planetColumns::referenceMantleDensityKilogramsPerCubicMeter, mantlePhase.specificHeatJoulesPerKilogramKelvin,
        planetColumns::mantleThermalExpansionCoefficientPerKelvin,
        columns.parameters.surfaceGravityMetersPerSecondSquared);
    context.coreHeatCapacityJoulesPerKelvin =
        columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin;
    if (climateCirculationEligible) {
        populateThermalClimateCirculationFields(columns, beginSeconds + 0.5 * durationSeconds, context, workQueue,
                                                stepClimateCache);
    }
}

ThermalEvolutionContext prepareThermalColumnRadiativeInputs(const planetColumns::PlanetColumns& columns,
                                                            double beginSeconds, double durationSeconds,
                                                            std::vector<double>& latitudeFactorsOutput,
                                                            core::WorkQueue* workQueue,
                                                            columnClimate::StepClimateTransferCache* stepClimateCache) {
    ThermalEvolutionContext context{};
    prepareThermalColumnRadiativeInputsInto(columns, beginSeconds, durationSeconds, latitudeFactorsOutput, context,
                                            workQueue, stepClimateCache);
    return context;
}

} // namespace derivean::simulation::columnThermal::detail
