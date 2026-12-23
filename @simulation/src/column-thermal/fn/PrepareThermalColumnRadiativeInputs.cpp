#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/fn/RadiogenicHeat.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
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
constexpr double hotAtmosphericSkinThresholdTemperatureKelvin = 2000.0;
constexpr double hotAtmosphericSilicateVaporPressureThresholdPascals = 100.0;
constexpr double postSolidificationSteamResolutionTemperatureKelvin = 340.0;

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
        while (remainingSeconds > 0.0 && candidateStepSeconds < maximumSolidThermalSubstepSeconds) {
            if (remainingSeconds <= candidateStepSeconds * 1.5) {
                durations.push_back(remainingSeconds);
                remainingSeconds = 0.0;
                break;
            }
            durations.push_back(candidateStepSeconds);
            remainingSeconds -= candidateStepSeconds;
            candidateStepSeconds *= fluidLidThermalGrowthRatio;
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

void computeNormalizedLatitudeInsolationFactors(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                bool uniformInsolationControl, double meridionalHeatTransportFactor,
                                                std::vector<double>& factorsOutput) {
    const std::uint32_t count = grid.totalCellCount;
    if (uniformInsolationControl || count == 0U) {
        factorsOutput.clear();
        return;
    }
    factorsOutput.resize(count);
    const double dampingDivisor = 1.0 + std::max(meridionalHeatTransportFactor, 0.0);
    world::CompensatedSum weightedSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double rawFactor = annualMeanLatitudeInsolationFactor(grid.cellDirections[columnIndex].coordinateY);
        const double factor = std::max(0.05, 1.0 + (rawFactor - 1.0) / dampingDivisor);
        factorsOutput[columnIndex] = factor;
        world::accumulate(weightedSum, grid.cellSolidAnglesSteradians[columnIndex] * factor);
        world::accumulate(solidAngleSum, grid.cellSolidAnglesSteradians[columnIndex]);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);
    const double meanFactor = totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 1.0;
    if (meanFactor > 0.0) {
        const double inverseMean = 1.0 / meanFactor;
        for (double& factor : factorsOutput) {
            factor *= inverseMean;
        }
    }
}

ThermalEvolutionContext prepareThermalColumnRadiativeInputs(const planetColumns::PlanetColumns& columns,
                                                            double beginSeconds, double durationSeconds,
                                                            std::vector<double>& latitudeFactorsOutput) {
    const auto& grid = *columns.grid;
    const std::uint32_t count = columns.columnCount();
    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    const double initialMeridionalHeatTransport =
        atmosphereActive ? columns.atmosphere.meridionalHeatTransportFactor : 0.0;
    computeNormalizedLatitudeInsolationFactors(grid, columns.parameters.uniformInsolationControl,
                                               initialMeridionalHeatTransport, latitudeFactorsOutput);

    // Fused pre-scan: count thin-lid / fluid-lid columns and compute initial global solid-angle mean temperature and
    // composition-weighted bare Bond albedo.
    std::uint32_t thinLidColumnCount = 0U;
    std::uint32_t activeFluidLidColumnCount = 0U;
    world::CompensatedSum totalSolidAngleSum{};
    world::CompensatedSum spatialSurfaceWaterMassSum{};
    world::CompensatedSum initialWeightedSurfaceTemperatureSum{};
    world::CompensatedSum weightedBareBondAlbedoSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double liquidFraction = columns.surfaceLiquidFraction[columnIndex];
        const double lithosphereMeters = columns.lithosphereThicknessMeters[columnIndex];
        const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
        if (liquidFraction > planetColumns::crustMeltPercolationThreshold || lithosphereMeters < 2000.0) {
            ++thinLidColumnCount;
        }
        if (smoothMeltMobilityFactor(liquidFraction) > 0.05 ||
            surfaceTemperature > planetColumns::basaltSolidusTemperatureKelvin) {
            ++activeFluidLidColumnCount;
        }
        const double basaltMass = columns.basaltMassKilograms[columnIndex];
        const double felsicMass = columns.felsicMassKilograms[columnIndex];
        const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
        const double crustMass = basaltMass + felsicMass + surfaceIronMass;
        const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
        const double ironFraction = crustMass > 0.0 ? std::clamp(surfaceIronMass / crustMass, 0.0, 1.0) : 0.0;
        const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
        const double columnBareAlbedo = basaltFraction * thermodynamics::basaltEquationOfState.surfaceBondAlbedo +
                                        felsicFraction * thermodynamics::felsicEquationOfState.surfaceBondAlbedo +
                                        ironFraction * thermodynamics::ironEquationOfState.surfaceBondAlbedo;
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        world::accumulate(totalSolidAngleSum, solidAngle);
        if (columns.waterMassKilograms[columnIndex] > 0.0) {
            world::accumulate(spatialSurfaceWaterMassSum, columns.waterMassKilograms[columnIndex]);
        }
        world::accumulate(initialWeightedSurfaceTemperatureSum, solidAngle * surfaceTemperature);
        world::accumulate(weightedBareBondAlbedoSum, solidAngle * columnBareAlbedo);
    }

    const double totalSolidAngle = std::max(world::combined(totalSolidAngleSum), 1.0e-12);
    const double totalSpatialSurfaceWaterMass = world::combined(spatialSurfaceWaterMassSum);
    const double initialMeanSurfaceTemperature =
        world::combined(initialWeightedSurfaceTemperatureSum) / totalSolidAngle;
    const double meanBareBondAlbedo =
        std::clamp(world::combined(weightedBareBondAlbedoSum) / totalSolidAngle, 0.0, 0.95);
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

    return ThermalEvolutionContext{
        .atmosphereActive = atmosphereActive,
        .totalSolidAngle = totalSolidAngle,
        .totalSpatialSurfaceWaterMassKilograms = totalSpatialSurfaceWaterMass,
        .meanBareBondAlbedo = meanBareBondAlbedo,
        .currentMeanSurfaceTemperatureKelvin = initialMeanSurfaceTemperature,
        .currentMeridionalHeatTransportFactor = initialMeridionalHeatTransport,
        .initialGreenhouseBlanketingFactor = initialGreenhouseBlanketing,
        .hasActiveFluidLidMelt = hasActiveFluidLidMelt,
        .needsThinLidResolution = (thinLidColumnCount * 100U >= count) || needsSteamCondensationResolution,
        .hasHotAtmosphericMagmaSkin =
            atmosphereActive && (columns.atmosphere.silicateVaporPartialPressurePascals >
                                     hotAtmosphericSilicateVaporPressureThresholdPascals ||
                                 (initialMeanSurfaceTemperature > hotAtmosphericSkinThresholdTemperatureKelvin &&
                                  initialNetRadiativeFlux > 1.0e4)),
        .coreAreaSquareMeters = 4.0 * std::numbers::pi * columns.core.radiusMeters * columns.core.radiusMeters,
        .coreBoundaryLayerThicknessMeters = std::min(referenceCoreMantleBoundaryLayerThicknessMeters,
                                                     std::max(1000.0, 0.5 * columns.core.radiusMeters)),
        .mantleDepthMeters = std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters),
        .coreHeatCapacityJoulesPerKelvin =
            columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin,
    };
}

} // namespace derivean::simulation::columnThermal::detail
