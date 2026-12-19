#include "column-thermal/fn/EvolveColumnThermal.hpp"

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
constexpr double magmaOceanGeometricSubstepThresholdSeconds = 1.0e10; // ~317 yr

struct SubstepForcing {
    double beginSeconds = 0.0;
    double endSeconds = 0.0;
    double durationSeconds = 0.0;
    double mantleRadiogenicJoulesPerKilogram = 0.0;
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

// Build either a geometric substep grid (to resolve fast 10^3-10^4 yr magma-ocean quenching smoothly inside a 1 Myr
// Deep Time step) or a compact uniform grid once the planet has a solid conductive lid.
[[nodiscard]] std::vector<SubstepForcing> buildSubstepForcings(double beginSeconds, double durationSeconds,
                                                               double presentSolarConstant,
                                                               bool needsQuenchResolution) {
    std::vector<double> durations;
    if (needsQuenchResolution && durationSeconds > magmaOceanGeometricSubstepThresholdSeconds) {
        constexpr std::uint32_t quenchSubstepCount = 48U;
        constexpr double growthRatio = 1.22;
        double weightSum = 0.0;
        double weight = 1.0;
        durations.resize(quenchSubstepCount);
        for (std::uint32_t index = 0U; index < quenchSubstepCount; ++index) {
            durations[index] = weight;
            weightSum += weight;
            weight *= growthRatio;
        }
        double accumulated = 0.0;
        for (std::uint32_t index = 0U; index + 1U < quenchSubstepCount; ++index) {
            durations[index] = durationSeconds * (durations[index] / weightSum);
            accumulated += durations[index];
        }
        durations.back() = std::max(durationSeconds - accumulated, 1.0e-9 * durationSeconds);
    } else {
        const std::uint32_t uniformCount = durationSeconds > 3.15576e14 ? 4U : 2U; // >10 Myr uses 4 substeps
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
            .mantleRadiogenicJoulesPerKilogram = integrateRadiogenicSpecificEnergyJoulesPerKilogram(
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
                                                                   bool symmetricControl) {
    const std::uint32_t count = grid.totalCellCount;
    std::vector<double> factors(count, 1.0);
    if (symmetricControl || count == 0U) {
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

[[nodiscard]] ColumnThermalTotals evolveSingleColumn(planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
                                                     double totalSolidAngle, double coreAreaSquareMeters,
                                                     double coreTemperatureStartKelvin, double latitudeFactor,
                                                     std::span<const SubstepForcing> substeps) noexcept {
    const auto& grid = *columns.grid;
    const double areaSquareMeters = grid.cellAreasSquareMeters[columnIndex];
    const double solidAngleFraction = grid.cellSolidAnglesSteradians[columnIndex] / totalSolidAngle;
    const double columnCoreBoundaryAreaSquareMeters = coreAreaSquareMeters * solidAngleFraction;

    const double mantleMass = columns.mantleMassKilograms[columnIndex];
    const double basaltMass = columns.basaltMassKilograms[columnIndex];
    const double felsicMass = columns.felsicMassKilograms[columnIndex];
    const double crustMass = basaltMass + felsicMass;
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

    double mantleEnergy = columns.mantleInternalEnergyJoules[columnIndex];
    double crustEnergy = columns.crustInternalEnergyJoules[columnIndex];
    double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    double crustTemperature = columns.crustTemperatureKelvin[columnIndex];
    double liquidFraction = columns.surfaceLiquidFraction[columnIndex];
    double skinTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    double lithosphereThickness = columns.lithosphereThicknessMeters[columnIndex];
    double solidificationTime = columns.solidificationTimeSeconds[columnIndex];
    double lastNetSurfaceFlux = 0.0;
    double lastBasalFlux = 0.0;

    ColumnThermalTotals totals{};
    for (const auto& substep : substeps) {
        const double radiogenicMantle = mantleMass * substep.mantleRadiogenicJoulesPerKilogram;
        const double radiogenicCrust = basaltMass * substep.basaltRadiogenicJoulesPerKilogram +
                                       felsicMass * substep.felsicRadiogenicJoulesPerKilogram;
        const double absorbedSolarFlux =
            0.25 * substep.solarConstantWattsPerSquareMeter * (1.0 - bondAlbedo) * latitudeFactor;

        const ImplicitTwoNodeParameters solverParameters{
            .areaSquareMeters = areaSquareMeters,
            .coreBoundaryAreaSquareMeters = columnCoreBoundaryAreaSquareMeters,
            .durationSeconds = substep.durationSeconds,
            .mantleMassKilograms = mantleMass,
            .crustMassKilograms = crustMass,
            .crustThicknessMeters = crustThicknessMeters,
            .lithosphereThicknessMeters = lithosphereThickness,
            .crustConductivityWattsPerMeterKelvin = crustConductivity,
            .emissivity = emissivity,
            .absorbedSolarFluxWattsPerSquareMeter = absorbedSolarFlux,
            .coreTemperatureKelvin = coreTemperatureStartKelvin,
            .mantleRadiogenicEnergyJoules = radiogenicMantle,
            .crustRadiogenicEnergyJoules = radiogenicCrust,
        };
        const ImplicitTwoNodeResult solved =
            solveImplicitTwoNodeThermalStep(mantleEnergy, crustEnergy, liquidFraction, solverParameters);

        mantleEnergy = solved.mantleEnergyJoules;
        mantleTemperature = solved.mantleTemperatureKelvin;
        crustEnergy = solved.crustEnergyJoules;
        crustTemperature = solved.crustTemperatureKelvin;
        liquidFraction = solved.liquidFraction;
        skinTemperature = solved.skinTemperatureKelvin;

        totals.radiogenicHeatJoules += radiogenicMantle + radiogenicCrust;
        totals.solarInputEnergyJoules += solved.solarEnergyJoules;
        totals.radiatedEnergyJoules += solved.radiatedEnergyJoules;
        totals.coreHeatExtractedJoules += solved.coreHeatExtractedJoules;
        lastNetSurfaceFlux =
            (solved.radiatedEnergyJoules - solved.solarEnergyJoules) / (areaSquareMeters * substep.durationSeconds);
        lastBasalFlux = solved.mantleToCrustEnergyJoules / (areaSquareMeters * substep.durationSeconds);

        if (liquidFraction <= planetColumns::crustMeltPercolationThreshold) {
            if (solidificationTime < 0.0) {
                solidificationTime = substep.endSeconds;
            }
            const double equilibriumThickness = computeEquilibriumLithosphereThicknessMeters(mantleTemperature);
            if (lithosphereThickness < equilibriumThickness) {
                const double grownThickness = std::sqrt(
                    lithosphereThickness * lithosphereThickness +
                    std::numbers::pi * lithosphereThermalDiffusivitySquareMetersPerSecond * substep.durationSeconds);
                lithosphereThickness = std::min(grownThickness, equilibriumThickness);
            } else {
                const double relaxationSeconds =
                    (equilibriumThickness * equilibriumThickness) /
                    (std::numbers::pi * lithosphereThermalDiffusivitySquareMetersPerSecond);
                const double decayFactor = std::exp(-substep.durationSeconds / std::max(relaxationSeconds, 1.0));
                lithosphereThickness =
                    equilibriumThickness + (lithosphereThickness - equilibriumThickness) * decayFactor;
            }
        } else {
            solidificationTime = -1.0;
            lithosphereThickness = planetColumns::minimumLithosphereThicknessMeters;
        }
        lithosphereThickness = std::clamp(lithosphereThickness, planetColumns::minimumLithosphereThicknessMeters,
                                          planetColumns::maximumLithosphereThicknessMeters);
    }

    columns.mantleInternalEnergyJoules[columnIndex] = mantleEnergy;
    columns.mantleTemperatureKelvin[columnIndex] = mantleTemperature;
    columns.crustInternalEnergyJoules[columnIndex] = crustEnergy;
    columns.crustTemperatureKelvin[columnIndex] = crustTemperature;
    columns.surfaceTemperatureKelvin[columnIndex] = skinTemperature;
    columns.surfaceLiquidFraction[columnIndex] = liquidFraction;
    columns.solidificationTimeSeconds[columnIndex] = solidificationTime;
    columns.lithosphereThicknessMeters[columnIndex] = lithosphereThickness;
    columns.surfaceHeatFluxWattsPerSquareMeter[columnIndex] = lastNetSurfaceFlux;
    columns.basalHeatFluxWattsPerSquareMeter[columnIndex] = lastBasalFlux;
    return totals;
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
    const std::vector<double> latitudeFactors = computeNormalizedLatitudeFactors(grid, columns.parameters.seed == 0U);

    bool needsQuenchResolution = false;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        if (columns.surfaceLiquidFraction[columnIndex] > 0.01 ||
            columns.lithosphereThicknessMeters[columnIndex] < 2000.0) {
            needsQuenchResolution = true;
            break;
        }
    }
    const std::vector<SubstepForcing> substeps =
        buildSubstepForcings(beginSeconds, durationSeconds, columns.parameters.presentSolarConstantWattsPerSquareMeter,
                             needsQuenchResolution);

    world::CompensatedSum totalSolidAngleSum{};
    for (const double solidAngle : grid.cellSolidAnglesSteradians) {
        world::accumulate(totalSolidAngleSum, solidAngle);
    }
    const double totalSolidAngle = std::max(world::combined(totalSolidAngleSum), 1.0e-12);
    const double coreAreaSquareMeters = 4.0 * std::numbers::pi * columns.core.radiusMeters * columns.core.radiusMeters;
    const double coreTemperatureStartKelvin = columns.core.temperatureKelvin;

    std::vector<ColumnThermalTotals> perColumnTotals(count);
    const auto evolveChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * parallelColumnChunkSize);
        const std::uint32_t endColumn =
            std::min<std::uint32_t>(count, beginColumn + static_cast<std::uint32_t>(parallelColumnChunkSize));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            if (cancellation.stop_requested()) {
                return;
            }
            perColumnTotals[columnIndex] =
                evolveSingleColumn(columns, columnIndex, totalSolidAngle, coreAreaSquareMeters,
                                   coreTemperatureStartKelvin, latitudeFactors[columnIndex], substeps);
            columns.crustAgeSeconds[columnIndex] += durationSeconds;
        }
    };

    const std::size_t chunkCount =
        (static_cast<std::size_t>(count) + parallelColumnChunkSize - 1U) / parallelColumnChunkSize;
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
    columns.core.temperatureKelvin =
        columns.core.internalEnergyJoules /
        (columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin);
    columns.cumulativeRadiatedEnergyJoules += world::combined(radiatedSum);
    columns.cumulativeSolarInputEnergyJoules += world::combined(solarSum);
    columns.cumulativeRadiogenicHeatJoules += world::combined(radiogenicSum);
    return {};
}

} // namespace derivean::simulation::columnThermal
