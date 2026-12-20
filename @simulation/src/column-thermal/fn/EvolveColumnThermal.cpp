// Cohesive parallel 1D radial column thermal evolution owner (~330 lines): builds adaptive magma-ocean quench vs.
// solid-lid implicit Backward-Euler substep schedules, evolves coupled core-mantle-crust-skin thermal balances in
// deterministic column chunks, and aggregates exact global energy ledgers with 1T == NT bitwise parity.
#include "column-thermal/fn/EvolveColumnThermal.hpp"

#include "chronology/constant/JulianTime.hpp"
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
constexpr double magmaOceanGeometricSubstepThresholdSeconds = 1.0e3 * chronology::secondsPerJulianYear;
constexpr double initialMagmaOceanQuenchSubstepSeconds = 10.0 * chronology::secondsPerJulianYear;
constexpr double magmaOceanQuenchGrowthRatio = 1.25;
constexpr double maximumSolidThermalSubstepSeconds = 1.0e6 * chronology::secondsPerJulianYear;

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
                                                               double presentSolarConstant,
                                                               bool needsQuenchResolution) {
    std::vector<double> durations;
    if (needsQuenchResolution && durationSeconds > magmaOceanGeometricSubstepThresholdSeconds) {
        // Fixed physical geometric schedule starting at 10 yr (independent of outer durationSeconds) so magma-ocean
        // solidification is strictly dt-invariant between 1 Myr/step and coarse multi-Myr steps.
        double remainingSeconds = durationSeconds;
        double candidateStepSeconds = initialMagmaOceanQuenchSubstepSeconds;
        while (remainingSeconds > 0.0 && candidateStepSeconds < maximumSolidThermalSubstepSeconds) {
            if (remainingSeconds <= candidateStepSeconds * 1.5) {
                durations.push_back(remainingSeconds);
                remainingSeconds = 0.0;
                break;
            }
            durations.push_back(candidateStepSeconds);
            remainingSeconds -= candidateStepSeconds;
            candidateStepSeconds *= magmaOceanQuenchGrowthRatio;
        }
        if (remainingSeconds > 0.0) {
            const std::uint32_t tailCount = std::max<std::uint32_t>(
                1U, static_cast<std::uint32_t>(std::ceil(remainingSeconds / maximumSolidThermalSubstepSeconds)));
            const double tailDuration = remainingSeconds / static_cast<double>(tailCount);
            durations.insert(durations.end(), tailCount, tailDuration);
        }
    } else {
        const std::uint32_t uniformCount = std::max<std::uint32_t>(
            2U, static_cast<std::uint32_t>(std::ceil(durationSeconds / maximumSolidThermalSubstepSeconds)));
        durations.assign(uniformCount, durationSeconds / static_cast<double>(uniformCount));
    }

    std::vector<SubstepForcing> substeps(durations.size());
    double cursor = beginSeconds;
    const double endSeconds = beginSeconds + durationSeconds;
    for (std::size_t index = 0U; index < durations.size(); ++index) {
        const double substepBegin = cursor;
        const double substepEnd = (index + 1U == durations.size()) ? endSeconds : (substepBegin + durations[index]);
        cursor = substepEnd;
        substeps[index] = SubstepForcing{
            .beginSeconds = substepBegin,
            .endSeconds = substepEnd,
            .durationSeconds = substepEnd - substepBegin,
            .bulkSilicateRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyJoulesPerKilogram(
                thermodynamics::forsteriteEquationOfState.radiogenicIsotopes,
                thermodynamics::forsteriteEquationOfState.radiogenicReferenceAgeSeconds, substepBegin, substepEnd),
            .basaltRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyJoulesPerKilogram(
                thermodynamics::basaltEquationOfState.radiogenicIsotopes,
                thermodynamics::basaltEquationOfState.radiogenicReferenceAgeSeconds, substepBegin, substepEnd),
            .felsicRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyJoulesPerKilogram(
                thermodynamics::felsicEquationOfState.radiogenicIsotopes,
                thermodynamics::felsicEquationOfState.radiogenicReferenceAgeSeconds, substepBegin, substepEnd),
            .solarConstantWattsPerSquareMeter =
                solarConstantAtElapsedSeconds(presentSolarConstant, 0.5 * (substepBegin + substepEnd)),
        };
    }
    return substeps;
}

[[nodiscard]] std::vector<double> computeNormalizedLatitudeFactors(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                   bool uniformInsolationControl) {
    const std::uint32_t count = grid.totalCellCount;
    std::vector<double> factors(count, 1.0);
    if (uniformInsolationControl || count == 0U) {
        return factors;
    }
    world::CompensatedSum weightedSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double factor = annualMeanLatitudeInsolationFactor(grid.cellDirections[columnIndex].coordinateY);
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
    double coreTemperatureKelvin, double latitudeFactor, const SubstepForcing& substep) noexcept {
    const auto& grid = *columns.grid;
    const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
    const double solidAngleFraction = grid.cellSolidAnglesSteradians[columnIndex] / totalSolidAngle;
    const double columnCoreBoundaryAreaSquareMeters = coreAreaSquareMeters * solidAngleFraction;

    const double mantleMass = columns.mantleMassKilograms[columnIndex];
    const double basaltMass = columns.basaltMassKilograms[columnIndex];
    const double felsicMass = columns.felsicMassKilograms[columnIndex];
    const double crustMass = basaltMass + felsicMass;
    const double totalSilicateMass = mantleMass + crustMass;
    const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
    const double crustThicknessMeters = std::max(
        1.0, (basaltMass / (planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * areaSquareMeters)) +
                 (felsicMass / (planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * areaSquareMeters)));

    const double emissivity = (1.0 - felsicFraction) * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                              felsicFraction * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity;
    const double bondAlbedo = (1.0 - felsicFraction) * thermodynamics::basaltEquationOfState.surfaceBondAlbedo +
                              felsicFraction * thermodynamics::felsicEquationOfState.surfaceBondAlbedo;
    const double crustConductivity =
        (1.0 - felsicFraction) * thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin +
        felsicFraction * thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;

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
        .crustThicknessMeters = crustThicknessMeters,
        .lithosphereThicknessMeters = thermalConductionLidMeters,
        .crustConductivityWattsPerMeterKelvin = crustConductivity,
        .emissivity = emissivity,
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
    const std::vector<double> latitudeFactors =
        computeNormalizedLatitudeFactors(grid, columns.parameters.uniformInsolationControl);

    // Trigger the 48-substep geometric magma-ocean quench schedule only during a planet-scale turbulent magma ocean
    // (>= 1% of columns above Costa et al. 2009 rheological lock-up phi_c = 0.40 or thin < 2 km global lid) so
    // sub-lockup mushy mid-ocean ridge crust under a solid ~280 K surface skin at 2-4.5 Gyr does not force all cold
    // solid columns into 48x redundant implicit thermal substeps (implicit Backward-Euler is unconditionally stable).
    std::uint32_t quenchColumnCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (columns.surfaceLiquidFraction[columnIndex] > planetColumns::crustMeltPercolationThreshold ||
            columns.lithosphereThicknessMeters[columnIndex] < 2000.0) {
            ++quenchColumnCount;
        }
    }
    const bool needsQuenchResolution = (quenchColumnCount * 100U >= count);
    const std::vector<SubstepForcing> substeps =
        buildSubstepForcings(beginSeconds, durationSeconds, columns.parameters.presentSolarConstantWattsPerSquareMeter,
                             needsQuenchResolution);

    world::CompensatedSum totalSolidAngleSum{};
    for (const double solidAngle : grid.cellSolidAnglesSteradians) {
        world::accumulate(totalSolidAngleSum, solidAngle);
    }
    const double totalSolidAngle = std::max(world::combined(totalSolidAngleSum), 1.0e-12);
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

    // Synchronized per-substep core update prevents core-temperature overshoot even on small planetary cores.
    for (const auto& substep : substeps) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column thermal evolution cancelled");
        }
        const double coreTemperatureSubstepStart = columns.core.temperatureKelvin;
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
                    mantleDepthMeters, coreTemperatureSubstepStart, latitudeFactors[columnIndex], substep);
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
        columns.cumulativeRadiatedEnergyJoules += world::combined(radiatedSum);
        columns.cumulativeSolarInputEnergyJoules += world::combined(solarSum);
        columns.cumulativeRadiogenicHeatJoules += world::combined(radiogenicSum);
    }
    return {};
}

} // namespace derivean::simulation::columnThermal
