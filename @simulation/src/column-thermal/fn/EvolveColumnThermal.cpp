// Cohesive parallel 1D radial column thermal evolution owner (~542 lines): builds adaptive fluid-lid solidification
// vs. solid-lid implicit Backward-Euler substep schedules, evolves coupled core-mantle-crust-skin thermal balances in
// deterministic column chunks, and aggregates exact global energy ledgers with 1T == NT bitwise parity.
#include "column-thermal/fn/EvolveColumnThermal.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/fn/RadiogenicHeat.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::columnThermal {
namespace {

constexpr double initialHotAtmosphericSkinSubstepSeconds = 15.0;
constexpr double initialThinSolidLidThermalSubstepSeconds = 2.0e3 * chronology::secondsPerJulianYear;
constexpr double maximumActiveFluidLidThermalSubstepSeconds = 5.0 * chronology::secondsPerJulianYear;
constexpr double fluidLidThermalGrowthRatio = 1.25;
constexpr double maximumSolidThermalSubstepSeconds = 0.5e6 * chronology::secondsPerJulianYear;
constexpr double hotAtmosphericSkinThresholdTemperatureKelvin = 2000.0;
constexpr double hotAtmosphericSilicateVaporPressureThresholdPascals = 100.0;
constexpr double postSolidificationSteamResolutionTemperatureKelvin = 340.0;

struct SubstepForcing {
    double beginSeconds = 0.0;
    double endSeconds = 0.0;
    double durationSeconds = 0.0;
    double bulkSilicateRadiogenicJoulesPerKilogram = 0.0;
    double basaltRadiogenicJoulesPerKilogram = 0.0;
    double felsicRadiogenicJoulesPerKilogram = 0.0;
    double solarConstantWattsPerSquareMeter = 0.0;
};

struct ColumnThermalTotals {
    double radiatedEnergyJoules = 0.0;
    double solarInputEnergyJoules = 0.0;
    double radiogenicHeatJoules = 0.0;
    double coreHeatExtractedJoules = 0.0;
    double weightedSurfaceTemperature = 0.0;
};

[[nodiscard]] SubstepForcing buildSingleSubstepForcing(double substepBegin, double substepDuration,
                                                       double presentSolarConstant) noexcept {
    return SubstepForcing{
        .beginSeconds = substepBegin,
        .endSeconds = substepBegin + substepDuration,
        .durationSeconds = substepDuration,
        .bulkSilicateRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyOverDurationJoulesPerKilogram(
            thermodynamics::forsteriteEquationOfState.radiogenicIsotopes,
            thermodynamics::forsteriteEquationOfState.radiogenicReferenceAgeSeconds, substepBegin, substepDuration),
        .basaltRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyOverDurationJoulesPerKilogram(
            thermodynamics::basaltEquationOfState.radiogenicIsotopes,
            thermodynamics::basaltEquationOfState.radiogenicReferenceAgeSeconds, substepBegin, substepDuration),
        .felsicRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyOverDurationJoulesPerKilogram(
            thermodynamics::felsicEquationOfState.radiogenicIsotopes,
            thermodynamics::felsicEquationOfState.radiogenicReferenceAgeSeconds, substepBegin, substepDuration),
        .solarConstantWattsPerSquareMeter =
            solarConstantAtElapsedSeconds(presentSolarConstant, substepBegin + 0.5 * substepDuration),
    };
}

[[nodiscard]] std::vector<SubstepForcing> buildSubstepForcings(double beginSeconds, double durationSeconds,
                                                               double presentSolarConstant, bool needsThinLidResolution,
                                                               bool hasActiveFluidLidMelt,
                                                               double initialGreenhouseBlanketing) {
    // Under a thick greenhouse blanket (G > 1), fluid-lid radiative cooling timescale lengthens proportionally to G.
    // In vacuum (G == 1), fluid-lid step caps remain unchanged. Using one unified geometric schedule eliminates the
    // step-count discontinuity that previously occurred at duration == 1,000 yr.
    const double effectiveInitialFluidLidStep =
        maximumActiveFluidLidThermalSubstepSeconds * std::clamp(initialGreenhouseBlanketing, 1.0, 1000.0);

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

    std::vector<SubstepForcing> substeps(durations.size());
    double elapsedOffsetSeconds = 0.0;
    for (std::size_t index = 0U; index < durations.size(); ++index) {
        const double substepDuration = durations[index];
        const double substepBegin = beginSeconds + elapsedOffsetSeconds;
        elapsedOffsetSeconds += substepDuration;
        substeps[index] = buildSingleSubstepForcing(substepBegin, substepDuration, presentSolarConstant);
    }
    return substeps;
}

void computeNormalizedLatitudeFactors(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                      bool uniformInsolationControl, double meridionalHeatTransportFactor,
                                      std::vector<double>& factorsOut) {
    const std::uint32_t count = grid.totalCellCount;
    if (uniformInsolationControl || count == 0U) {
        factorsOut.clear();
        return;
    }
    factorsOut.resize(count);
    const double dampingDivisor = 1.0 + std::max(meridionalHeatTransportFactor, 0.0);
    world::CompensatedSum weightedSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double rawFactor = annualMeanLatitudeInsolationFactor(grid.cellDirections[columnIndex].coordinateY);
        const double factor = std::max(0.05, 1.0 + (rawFactor - 1.0) / dampingDivisor);
        factorsOut[columnIndex] = factor;
        world::accumulate(weightedSum, grid.cellSolidAnglesSteradians[columnIndex] * factor);
        world::accumulate(solidAngleSum, grid.cellSolidAnglesSteradians[columnIndex]);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);
    const double meanFactor = totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 1.0;
    if (meanFactor > 0.0) {
        const double inverseMean = 1.0 / meanFactor;
        for (double& factor : factorsOut) {
            factor *= inverseMean;
        }
    }
}

[[nodiscard]] ColumnThermalTotals evolveSingleColumnSubstep(
    planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double totalSolidAngle,
    double coreAreaSquareMeters, double coreBoundaryLayerThicknessMeters, double mantleDepthMeters,
    double coreTemperatureKelvin, double latitudeFactor, double greenhouseBlanketingFactor,
    double atmosphericInfraredOpticalDepth, double atmosphericShortwaveAlbedo, bool atmosphereActive,
    const SubstepForcing& substep) noexcept {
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
    const double bareBondAlbedo = basaltFraction * thermodynamics::basaltEquationOfState.surfaceBondAlbedo +
                                  felsicFraction * thermodynamics::felsicEquationOfState.surfaceBondAlbedo +
                                  ironFraction * thermodynamics::ironEquationOfState.surfaceBondAlbedo;
    const double bondAlbedo = atmosphereActive
                                  ? std::clamp(1.0 - (1.0 - bareBondAlbedo) * (1.0 - atmosphericShortwaveAlbedo),
                                               bareBondAlbedo, std::max(bareBondAlbedo, 0.72))
                                  : bareBondAlbedo;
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

    const double absorbedSolarFlux =
        0.25 * substep.solarConstantWattsPerSquareMeter * (1.0 - bondAlbedo) * latitudeFactor;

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

    return ColumnThermalTotals{
        .radiatedEnergyJoules = solved.radiatedEnergyJoules,
        .solarInputEnergyJoules = solved.solarEnergyJoules,
        .radiogenicHeatJoules = radiogenicMantle + radiogenicCrust,
        .coreHeatExtractedJoules = solved.coreHeatExtractedJoules,
        .weightedSurfaceTemperature = solidAngle * solved.skinTemperatureKelvin,
    };
}

void accumulateCompensatedEnergy(double& totalJoules, double& compensationJoules, double incrementJoules) noexcept {
    const double nextTotal = totalJoules + incrementJoules;
    if (std::abs(totalJoules) >= std::abs(incrementJoules)) {
        compensationJoules += (totalJoules - nextTotal) + incrementJoules;
    } else {
        compensationJoules += (incrementJoules - nextTotal) + totalJoules;
    }
    totalJoules = nextTotal;
}

} // namespace

std::expected<void, std::string> evolveColumnThermal(planetColumns::PlanetColumns& columns,
                                                     const time::PhysicalInterval& interval,
                                                     std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column thermal evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column thermal evolution requires a positive step duration");
    }

    const auto& grid = *columns.grid;
    const std::uint32_t count = columns.columnCount();
    const double beginSeconds = interval.beginSeconds.toDouble();
    const bool atmosphereActive =
        columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0;
    double currentMeridionalHeatTransport = atmosphereActive ? columns.atmosphere.meridionalHeatTransportFactor : 0.0;
    thread_local std::vector<double> scratchLatitudeFactors;
    computeNormalizedLatitudeFactors(grid, columns.parameters.uniformInsolationControl, currentMeridionalHeatTransport,
                                     scratchLatitudeFactors);
    const double* latitudeFactorData = scratchLatitudeFactors.empty() ? nullptr : scratchLatitudeFactors.data();

    // Fused pre-scan: count thin-lid / fluid-lid columns and compute initial global solid-angle mean temperature and
    // composition-weighted bare Bond albedo.
    std::uint32_t thinLidColumnCount = 0U;
    std::uint32_t activeFluidLidColumnCount = 0U;
    world::CompensatedSum totalSolidAngleSum{};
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
        world::accumulate(initialWeightedSurfaceTemperatureSum, solidAngle * surfaceTemperature);
        world::accumulate(weightedBareBondAlbedoSum, solidAngle * columnBareAlbedo);
    }
    const double totalSolidAngle = std::max(world::combined(totalSolidAngleSum), 1.0e-12);
    double currentMeanSurfaceTemperature = world::combined(initialWeightedSurfaceTemperatureSum) / totalSolidAngle;
    const double meanBareBondAlbedo =
        std::clamp(world::combined(weightedBareBondAlbedoSum) / totalSolidAngle, 0.0, 0.95);
    double initialGreenhouseBlanketing = 1.0;
    double initialEffectiveBondAlbedo = meanBareBondAlbedo;
    if (atmosphereActive) {
        const auto initialRadiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
            columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared, currentMeanSurfaceTemperature,
            meanBareBondAlbedo);
        initialGreenhouseBlanketing = initialRadiative.greenhouseBlanketingFactor;
        initialEffectiveBondAlbedo = initialRadiative.effectiveBondAlbedo;
    }

    const double initialBlackbodyFlux = 0.94 * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                        currentMeanSurfaceTemperature * currentMeanSurfaceTemperature *
                                        currentMeanSurfaceTemperature * currentMeanSurfaceTemperature;
    const double initialAbsorbedSolarFlux =
        0.25 * solarConstantAtElapsedSeconds(columns.parameters.presentSolarConstantWattsPerSquareMeter, beginSeconds) *
        (1.0 - initialEffectiveBondAlbedo);
    const double initialNetRadiativeFlux =
        (initialBlackbodyFlux / std::max(initialGreenhouseBlanketing, 1.0)) - initialAbsorbedSolarFlux;
    const bool hasActiveFluidLidMelt = (activeFluidLidColumnCount * 100U >= count);
    const bool needsSteamCondensationResolution =
        atmosphereActive && currentMeanSurfaceTemperature > postSolidificationSteamResolutionTemperatureKelvin &&
        durationSeconds > initialThinSolidLidThermalSubstepSeconds && std::abs(initialNetRadiativeFlux) > 15.0;
    const bool needsThinLidResolution = (thinLidColumnCount * 100U >= count) || needsSteamCondensationResolution;

    const bool hasHotAtmosphericMagmaSkin =
        atmosphereActive &&
        (columns.atmosphere.silicateVaporPartialPressurePascals > hotAtmosphericSilicateVaporPressureThresholdPascals ||
         (currentMeanSurfaceTemperature > hotAtmosphericSkinThresholdTemperatureKelvin &&
          initialNetRadiativeFlux > 1.0e4));
    const double coreAreaSquareMeters = 4.0 * std::numbers::pi * columns.core.radiusMeters * columns.core.radiusMeters;
    const double coreBoundaryLayerThicknessMeters =
        std::min(referenceCoreMantleBoundaryLayerThicknessMeters, std::max(1000.0, 0.5 * columns.core.radiusMeters));
    const double mantleDepthMeters =
        std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);
    const double coreHeatCapacity =
        columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin;

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    std::array<ColumnThermalTotals, planetColumns::deterministicStackChunkCapacity> stackChunkTotals{};
    std::vector<ColumnThermalTotals> heapChunkTotals;
    ColumnThermalTotals* chunkTotals = stackChunkTotals.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapChunkTotals.resize(chunkCount);
        chunkTotals = heapChunkTotals.data();
    }

    const auto executeSubstep = [&](const SubstepForcing& substep,
                                    double& substepGreenhouseOut) -> std::expected<void, std::string> {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column thermal evolution cancelled");
        }
        const double coreTemperatureSubstepStart = columns.core.temperatureKelvin;
        double substepGreenhouseBlanketing = 1.0;
        double substepInfraredOpticalDepth = 0.0;
        double substepAtmosphericShortwaveAlbedo = 0.0;
        if (atmosphereActive) {
            const auto radiative = columnAtmosphere::evaluateAtmosphericRadiativeProperties(
                columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
                currentMeanSurfaceTemperature, meanBareBondAlbedo);
            substepGreenhouseBlanketing = radiative.greenhouseBlanketingFactor;
            substepInfraredOpticalDepth = radiative.infraredOpticalDepth;
            substepAtmosphericShortwaveAlbedo = radiative.atmosphericShortwaveAlbedo;
            if (!columns.parameters.uniformInsolationControl &&
                std::abs(radiative.meridionalHeatTransportFactor - currentMeridionalHeatTransport) > 0.02) {
                currentMeridionalHeatTransport = radiative.meridionalHeatTransportFactor;
                computeNormalizedLatitudeFactors(grid, false, currentMeridionalHeatTransport, scratchLatitudeFactors);
                latitudeFactorData = scratchLatitudeFactors.empty() ? nullptr : scratchLatitudeFactors.data();
            }
        }
        substepGreenhouseOut = substepGreenhouseBlanketing;

        planetColumns::dispatchDeterministicChunks(
            count, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum radiatedSum{};
                world::CompensatedSum solarSum{};
                world::CompensatedSum radiogenicSum{};
                world::CompensatedSum coreExtractedSum{};
                world::CompensatedSum weightedTemperatureSum{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    if (cancellation.stop_requested()) {
                        return;
                    }
                    const double latitudeFactor = latitudeFactorData != nullptr ? latitudeFactorData[columnIndex] : 1.0;
                    const ColumnThermalTotals columnTotals = evolveSingleColumnSubstep(
                        columns, static_cast<std::uint32_t>(columnIndex), totalSolidAngle, coreAreaSquareMeters,
                        coreBoundaryLayerThicknessMeters, mantleDepthMeters, coreTemperatureSubstepStart,
                        latitudeFactor, substepGreenhouseBlanketing, substepInfraredOpticalDepth,
                        substepAtmosphericShortwaveAlbedo, atmosphereActive, substep);
                    world::accumulate(radiatedSum, columnTotals.radiatedEnergyJoules);
                    world::accumulate(solarSum, columnTotals.solarInputEnergyJoules);
                    world::accumulate(radiogenicSum, columnTotals.radiogenicHeatJoules);
                    world::accumulate(coreExtractedSum, columnTotals.coreHeatExtractedJoules);
                    world::accumulate(weightedTemperatureSum, columnTotals.weightedSurfaceTemperature);
                }
                chunkTotals[chunkIndex] = ColumnThermalTotals{
                    .radiatedEnergyJoules = world::combined(radiatedSum),
                    .solarInputEnergyJoules = world::combined(solarSum),
                    .radiogenicHeatJoules = world::combined(radiogenicSum),
                    .coreHeatExtractedJoules = world::combined(coreExtractedSum),
                    .weightedSurfaceTemperature = world::combined(weightedTemperatureSum),
                };
            });
        if (cancellation.stop_requested()) {
            return std::unexpected("Column thermal evolution cancelled");
        }

        world::CompensatedSum radiatedSum{};
        world::CompensatedSum solarSum{};
        world::CompensatedSum radiogenicSum{};
        world::CompensatedSum coreExtractedSum{};
        world::CompensatedSum weightedTemperatureSum{};
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const auto& chunk = chunkTotals[chunkIndex];
            world::accumulate(radiatedSum, chunk.radiatedEnergyJoules);
            world::accumulate(solarSum, chunk.solarInputEnergyJoules);
            world::accumulate(radiogenicSum, chunk.radiogenicHeatJoules);
            world::accumulate(coreExtractedSum, chunk.coreHeatExtractedJoules);
            world::accumulate(weightedTemperatureSum, chunk.weightedSurfaceTemperature);
        }
        columns.core.internalEnergyJoules -= world::combined(coreExtractedSum);
        columns.core.temperatureKelvin = columns.core.internalEnergyJoules / std::max(coreHeatCapacity, 1.0);
        accumulateCompensatedEnergy(columns.cumulativeRadiatedEnergyJoules,
                                    columns.cumulativeRadiatedEnergyCompensationJoules, world::combined(radiatedSum));
        accumulateCompensatedEnergy(columns.cumulativeSolarInputEnergyJoules,
                                    columns.cumulativeSolarInputEnergyCompensationJoules, world::combined(solarSum));
        accumulateCompensatedEnergy(columns.cumulativeRadiogenicHeatJoules,
                                    columns.cumulativeRadiogenicHeatCompensationJoules, world::combined(radiogenicSum));
        currentMeanSurfaceTemperature = world::combined(weightedTemperatureSum) / totalSolidAngle;
        return {};
    };

    if (hasHotAtmosphericMagmaSkin && durationSeconds > initialHotAtmosphericSkinSubstepSeconds) {
        // Above ~2000 K (or P_SiO > 100 Pa) with an active atmosphere, rapid radiative quench can collapse silicate
        // rock-vapor optical depth on a tens-of-seconds timescale. Start at 15 s and grow gently (1.35x) while
        // temperature or greenhouse blanketing is actively changing, accelerating cleanly (3.5x) when greenhouse
        // blanketing holds the cooling timescale steady across seconds-to-decades.
        double elapsedOffsetSeconds = 0.0;
        double candidateStepSeconds = initialHotAtmosphericSkinSubstepSeconds;
        const double maximumStepSeconds = maximumSolidThermalSubstepSeconds;
        double previousGreenhouseBlanketing = initialGreenhouseBlanketing;
        std::uint32_t hotSubstepIndex = 0U;
        while (elapsedOffsetSeconds < durationSeconds) {
            const double remainingSeconds = durationSeconds - elapsedOffsetSeconds;
            const double substepDuration =
                (remainingSeconds <= candidateStepSeconds * 1.5 || candidateStepSeconds >= maximumStepSeconds)
                    ? std::min(remainingSeconds, maximumStepSeconds)
                    : candidateStepSeconds;
            const double previousMeanTemperature = currentMeanSurfaceTemperature;
            const SubstepForcing substep =
                buildSingleSubstepForcing(beginSeconds + elapsedOffsetSeconds, substepDuration,
                                          columns.parameters.presentSolarConstantWattsPerSquareMeter);
            double substepGreenhouse = 1.0;
            if (auto executed = executeSubstep(substep, substepGreenhouse); !executed) {
                return executed;
            }
            elapsedOffsetSeconds += substepDuration;
            const double deltaTemperature = std::abs(currentMeanSurfaceTemperature - previousMeanTemperature);
            const double relativeGreenhouseDelta = std::abs(substepGreenhouse - previousGreenhouseBlanketing) /
                                                   std::max(previousGreenhouseBlanketing, 1.0);
            previousGreenhouseBlanketing = substepGreenhouse;
            const bool quenchSettled =
                hotSubstepIndex >= 1U && deltaTemperature < 1.0 && relativeGreenhouseDelta < 1.0e-3;
            const double growthFactor = quenchSettled ? 3.5 : 1.35;
            candidateStepSeconds = std::min(maximumStepSeconds, substepDuration * growthFactor);
            ++hotSubstepIndex;
        }
        return {};
    }

    const std::vector<SubstepForcing> substeps =
        buildSubstepForcings(beginSeconds, durationSeconds, columns.parameters.presentSolarConstantWattsPerSquareMeter,
                             needsThinLidResolution, hasActiveFluidLidMelt, initialGreenhouseBlanketing);
    for (const auto& substep : substeps) {
        double unusedGreenhouse = 1.0;
        if (auto executed = executeSubstep(substep, unusedGreenhouse); !executed) {
            return executed;
        }
    }
    return {};
}

} // namespace derivean::simulation::columnThermal
