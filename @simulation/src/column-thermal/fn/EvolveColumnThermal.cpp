// Cohesive parallel 1D radial column thermal evolution owner (~445 lines): builds adaptive fluid-lid solidification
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
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::columnThermal {
namespace {

constexpr std::size_t parallelColumnChunkSize = 512U;
constexpr double fluidLidGeometricSubstepThresholdSeconds = 1.0e3 * chronology::secondsPerJulianYear;
constexpr double initialHotAtmosphericSkinSubstepSeconds = 15.0;
constexpr double initialFluidLidThermalSubstepSeconds = 10.0 * chronology::secondsPerJulianYear;
constexpr double initialThinSolidLidThermalSubstepSeconds = 2.0e3 * chronology::secondsPerJulianYear;
constexpr double maximumActiveFluidLidThermalSubstepSeconds = 5.0 * chronology::secondsPerJulianYear;
constexpr double fluidLidThermalGrowthRatio = 1.25;
constexpr double maximumSolidThermalSubstepSeconds = 0.5e6 * chronology::secondsPerJulianYear;
constexpr double hotAtmosphericSkinThresholdTemperatureKelvin = 2000.0;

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
};

[[nodiscard]] std::vector<SubstepForcing> buildSubstepForcings(double beginSeconds, double durationSeconds,
                                                               double presentSolarConstant, bool needsThinLidResolution,
                                                               bool hasActiveFluidLidMelt,
                                                               bool hasHotAtmosphericMagmaSkin) {
    std::vector<double> durations;
    if (hasHotAtmosphericMagmaSkin && durationSeconds > initialHotAtmosphericSkinSubstepSeconds) {
        // Above ~2000 K with an active atmosphere, rapid radiative quench collapses silicate rock-vapor optical depth
        // on a tens-of-seconds timescale; a 15 s geometric ramp resolves the greenhouse transition without freezing
        // initial blanketing across coarse Day-Time (3600 s) or Deep-Time steps.
        double remainingSeconds = durationSeconds;
        double candidateStepSeconds = initialHotAtmosphericSkinSubstepSeconds;
        const double maximumGeometricStep = durationSeconds <= fluidLidGeometricSubstepThresholdSeconds
                                                ? maximumActiveFluidLidThermalSubstepSeconds
                                                : maximumSolidThermalSubstepSeconds;
        while (remainingSeconds > 0.0 && candidateStepSeconds < maximumGeometricStep) {
            if (remainingSeconds <= candidateStepSeconds * 1.5) {
                durations.push_back(remainingSeconds);
                remainingSeconds = 0.0;
                break;
            }
            durations.push_back(candidateStepSeconds);
            remainingSeconds -= candidateStepSeconds;
            candidateStepSeconds *= 1.35;
        }
        if (remainingSeconds > 0.0) {
            const std::uint32_t tailCount = std::max<std::uint32_t>(
                1U, static_cast<std::uint32_t>(std::ceil(remainingSeconds / maximumGeometricStep)));
            const double tailDuration = remainingSeconds / static_cast<double>(tailCount);
            durations.insert(durations.end(), tailCount, tailDuration);
        }
    } else if (hasActiveFluidLidMelt && durationSeconds <= fluidLidGeometricSubstepThresholdSeconds) {
        const std::uint32_t fineCount = std::max<std::uint32_t>(
            1U, static_cast<std::uint32_t>(std::ceil(durationSeconds / maximumActiveFluidLidThermalSubstepSeconds)));
        durations.assign(fineCount, durationSeconds / static_cast<double>(fineCount));
    } else if ((hasActiveFluidLidMelt || needsThinLidResolution) &&
               durationSeconds > fluidLidGeometricSubstepThresholdSeconds) {
        // Fixed physical geometric schedule (10 yr when turbulent fluid lid is active, 2 kyr when conductive solid
        // crust is thickening) so solidification is dt-invariant without re-running turbulent substeps on solid rock.
        double remainingSeconds = durationSeconds;
        double candidateStepSeconds =
            hasActiveFluidLidMelt ? initialFluidLidThermalSubstepSeconds : initialThinSolidLidThermalSubstepSeconds;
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
        const double substepEnd = beginSeconds + elapsedOffsetSeconds;
        substeps[index] = SubstepForcing{
            .beginSeconds = substepBegin,
            .endSeconds = substepEnd,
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
    return substeps;
}

[[nodiscard]] std::vector<double> computeNormalizedLatitudeFactors(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                   bool uniformInsolationControl,
                                                                   double meridionalHeatTransportFactor) {
    const std::uint32_t count = grid.totalCellCount;
    std::vector<double> factors(count, 1.0);
    if (uniformInsolationControl || count == 0U) {
        return factors;
    }
    const double dampingDivisor = 1.0 + std::max(meridionalHeatTransportFactor, 0.0);
    world::CompensatedSum weightedSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double rawFactor = annualMeanLatitudeInsolationFactor(grid.cellDirections[columnIndex].coordinateY);
        const double factor = std::max(0.05, 1.0 + (rawFactor - 1.0) / dampingDivisor);
        factors[columnIndex] = factor;
        world::accumulate(weightedSum, grid.cellSolidAnglesSteradians[columnIndex] * factor);
        world::accumulate(solidAngleSum, grid.cellSolidAnglesSteradians[columnIndex]);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);
    const double meanFactor = totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 1.0;
    if (meanFactor > 0.0) {
        for (double& factor : factors) {
            factor /= meanFactor;
        }
    }
    return factors;
}

[[nodiscard]] ColumnThermalTotals evolveSingleColumnSubstep(
    planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double totalSolidAngle,
    double coreAreaSquareMeters, double coreBoundaryLayerThicknessMeters, double mantleDepthMeters,
    double coreTemperatureKelvin, double latitudeFactor, double greenhouseBlanketingFactor, bool atmosphereActive,
    const SubstepForcing& substep) noexcept {
    const auto& grid = *columns.grid;
    const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
    const double solidAngleFraction = grid.cellSolidAnglesSteradians[columnIndex] / totalSolidAngle;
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
    const double felsicSilicateShare =
        silicateCrustMass > 0.0 ? std::clamp(felsicMass / silicateCrustMass, 0.0, 1.0) : 0.0;
    const double crustThicknessMeters = std::max(
        1.0, (basaltMass / (planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * areaSquareMeters)) +
                 (felsicMass / (planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * areaSquareMeters)) +
                 (surfaceIronMass / (planetColumns::referenceIronDensityKilogramsPerCubicMeter * areaSquareMeters)));

    const double emissivity =
        (1.0 - felsicSilicateShare) * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
        felsicSilicateShare * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity;
    const double bareBondAlbedo =
        (1.0 - felsicSilicateShare) * thermodynamics::basaltEquationOfState.surfaceBondAlbedo +
        felsicSilicateShare * thermodynamics::felsicEquationOfState.surfaceBondAlbedo;
    const double bondAlbedo = atmosphereActive
                                  ? columnAtmosphere::evaluateAtmosphericRadiativeProperties(
                                        columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
                                        columns.surfaceTemperatureKelvin[columnIndex], bareBondAlbedo)
                                        .effectiveBondAlbedo
                                  : bareBondAlbedo;
    const double effectiveRadiativeEmissivity =
        atmosphereActive ? std::max(1.0e-5, emissivity / std::max(greenhouseBlanketingFactor, 1.0)) : emissivity;
    const double crustConductivity =
        (1.0 - felsicSilicateShare) * thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin +
        felsicSilicateShare * thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;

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
    columns.surfaceHeatFluxWattsPerSquareMeter[columnIndex] =
        (solved.radiatedEnergyJoules - solved.solarEnergyJoules) / (areaSquareMeters * substep.durationSeconds);
    columns.basalHeatFluxWattsPerSquareMeter[columnIndex] =
        solved.mantleToCrustEnergyJoules / (areaSquareMeters * substep.durationSeconds);

    const double equilibriumThickness = computeEquilibriumLithosphereThicknessMeters(solved.mantleTemperatureKelvin);
    columns.lithosphereThicknessMeters[columnIndex] =
        advanceLithosphereThicknessMetersSmooth(columns.lithosphereThicknessMeters[columnIndex], equilibriumThickness,
                                                solved.liquidFraction, substep.durationSeconds);

    // Smooth crust age accumulation: solid rock ages at rate (1 - mobility), molten rock resets smoothly on remelting.
    const double mobility = smoothMeltMobilityFactor(solved.liquidFraction);
    const double ageRetention =
        std::exp(-(mobility * substep.durationSeconds) / moltenLithosphereErosionTimescaleSeconds);
    columns.crustAgeSeconds[columnIndex] =
        columns.crustAgeSeconds[columnIndex] * ageRetention + (1.0 - mobility) * substep.durationSeconds;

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
    const double meridionalHeatTransport = atmosphereActive ? columns.atmosphere.meridionalHeatTransportFactor : 0.0;
    const std::vector<double> latitudeFactors =
        computeNormalizedLatitudeFactors(grid, columns.parameters.uniformInsolationControl, meridionalHeatTransport);

    // Trigger fine fluid-lid cooling resolution (<= 5 yr on short phase-transition windows, geometric 10 yr * 1.25^k on
    // long intervals) only while >= 1% of columns are actively crossing the liquid-to-solid transition or have a thin
    // (< 2 km) thermal lid so cold solid planets at 2-4.5 Gyr avoid redundant substeps.
    std::uint32_t thinLidColumnCount = 0U;
    std::uint32_t activeFluidLidColumnCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double liquidFraction = columns.surfaceLiquidFraction[columnIndex];
        const double lithosphereMeters = columns.lithosphereThicknessMeters[columnIndex];
        if (liquidFraction > planetColumns::crustMeltPercolationThreshold || lithosphereMeters < 2000.0) {
            ++thinLidColumnCount;
        }
        if (smoothMeltMobilityFactor(liquidFraction) > 0.05 ||
            columns.surfaceTemperatureKelvin[columnIndex] > planetColumns::basaltSolidusTemperatureKelvin) {
            ++activeFluidLidColumnCount;
        }
    }
    const bool needsThinLidResolution = (thinLidColumnCount * 100U >= count);
    const bool hasActiveFluidLidMelt = (activeFluidLidColumnCount * 100U >= count);
    world::CompensatedSum totalSolidAngleSum{};
    world::CompensatedSum initialWeightedSurfaceTemperatureSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        world::accumulate(totalSolidAngleSum, solidAngle);
        world::accumulate(initialWeightedSurfaceTemperatureSum,
                          solidAngle * columns.surfaceTemperatureKelvin[columnIndex]);
    }
    const double totalSolidAngle = std::max(world::combined(totalSolidAngleSum), 1.0e-12);
    const double initialMeanSurfaceTemperature =
        world::combined(initialWeightedSurfaceTemperatureSum) / totalSolidAngle;
    const bool hasHotAtmosphericMagmaSkin =
        atmosphereActive && (initialMeanSurfaceTemperature > hotAtmosphericSkinThresholdTemperatureKelvin ||
                             columns.atmosphere.atmosphericSilicateVaporMassKilograms > 0.0);
    const std::vector<SubstepForcing> substeps =
        buildSubstepForcings(beginSeconds, durationSeconds, columns.parameters.presentSolarConstantWattsPerSquareMeter,
                             needsThinLidResolution, hasActiveFluidLidMelt, hasHotAtmosphericMagmaSkin);
    const double coreAreaSquareMeters = 4.0 * std::numbers::pi * columns.core.radiusMeters * columns.core.radiusMeters;
    const double coreBoundaryLayerThicknessMeters =
        std::min(referenceCoreMantleBoundaryLayerThicknessMeters, std::max(1000.0, 0.5 * columns.core.radiusMeters));
    const double mantleDepthMeters =
        std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);
    const double coreHeatCapacity =
        columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin;

    std::vector<ColumnThermalTotals> perColumnTotals(count);
    const std::size_t chunkCount =
        (static_cast<std::size_t>(count) + parallelColumnChunkSize - 1U) / parallelColumnChunkSize;

    // Synchronized per-substep core and atmospheric greenhouse blanketing update prevents overshoot across rapid
    // magma-ocean cooling transitions while keeping 1T == NT exact bitwise parity.
    for (const auto& substep : substeps) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column thermal evolution cancelled");
        }
        const double coreTemperatureSubstepStart = columns.core.temperatureKelvin;
        double substepGreenhouseBlanketing = 1.0;
        if (atmosphereActive) {
            world::CompensatedSum weightedTemperatureSum{};
            for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
                world::accumulate(weightedTemperatureSum, grid.cellSolidAnglesSteradians[columnIndex] *
                                                              columns.surfaceTemperatureKelvin[columnIndex]);
            }
            const double meanSurfaceTemperature = world::combined(weightedTemperatureSum) / totalSolidAngle;
            substepGreenhouseBlanketing =
                columnAtmosphere::evaluateAtmosphericRadiativeProperties(
                    columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared, meanSurfaceTemperature,
                    0.09)
                    .greenhouseBlanketingFactor;
        }
        const auto evolveChunk = [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * parallelColumnChunkSize);
            const std::uint32_t endColumn =
                std::min<std::uint32_t>(count, beginColumn + static_cast<std::uint32_t>(parallelColumnChunkSize));
            for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
                if (cancellation.stop_requested()) {
                    return;
                }
                perColumnTotals[columnIndex] = evolveSingleColumnSubstep(
                    columns, columnIndex, totalSolidAngle, coreAreaSquareMeters, coreBoundaryLayerThicknessMeters,
                    mantleDepthMeters, coreTemperatureSubstepStart, latitudeFactors[columnIndex],
                    substepGreenhouseBlanketing, atmosphereActive, substep);
            }
        };

        if (workQueue != nullptr && chunkCount > 1U) {
            workQueue->runBatch(chunkCount, evolveChunk);
        } else {
            for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                evolveChunk(chunkIndex);
            }
        }
        if (cancellation.stop_requested()) {
            return std::unexpected("Column thermal evolution cancelled");
        }

        world::CompensatedSum radiatedSum{};
        world::CompensatedSum solarSum{};
        world::CompensatedSum radiogenicSum{};
        world::CompensatedSum coreExtractedSum{};
        for (const auto& totals : perColumnTotals) {
            world::accumulate(radiatedSum, totals.radiatedEnergyJoules);
            world::accumulate(solarSum, totals.solarInputEnergyJoules);
            world::accumulate(radiogenicSum, totals.radiogenicHeatJoules);
            world::accumulate(coreExtractedSum, totals.coreHeatExtractedJoules);
        }
        columns.core.internalEnergyJoules -= world::combined(coreExtractedSum);
        columns.core.temperatureKelvin = columns.core.internalEnergyJoules / std::max(coreHeatCapacity, 1.0);
        accumulateCompensatedEnergy(columns.cumulativeRadiatedEnergyJoules,
                                    columns.cumulativeRadiatedEnergyCompensationJoules, world::combined(radiatedSum));
        accumulateCompensatedEnergy(columns.cumulativeSolarInputEnergyJoules,
                                    columns.cumulativeSolarInputEnergyCompensationJoules, world::combined(solarSum));
        accumulateCompensatedEnergy(columns.cumulativeRadiogenicHeatJoules,
                                    columns.cumulativeRadiogenicHeatCompensationJoules, world::combined(radiogenicSum));
    }
    return {};
}

} // namespace derivean::simulation::columnThermal
