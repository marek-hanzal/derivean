#include "planet-columns/fn/ColumnIsostasy.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::planetColumns {
namespace {

// Exact Airy + Pratt local isostatic balance down to common compensation depth Z_c = isostaticCompensationDepthMeters
// (Turcotte & Schubert 2014 Ch. 2 & Ch. 4; Jordan 1978; Schutt & Lesher 2006).
// Intentional simplification: local Airy-Pratt column compensation replaces full 2D flexural plate bending
// (D * nabla^4 w), which is exact at wavelengths >> flexural wavelength (~200-400 km, i.e. L5 column scale).
void computeColumnIsostasyInternal(PlanetColumns& columns, core::WorkQueue* workQueue,
                                   bool preserveFlexuralDeflection) {
    if (!columns.grid) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t count = grid.totalCellCount;
    columns.basaltThicknessMeters.resize(count, 0.0);
    columns.felsicThicknessMeters.resize(count, 0.0);
    if (preserveFlexuralDeflection) {
        columns.flexuralDeflectionMeters.resize(count, 0.0);
    } else {
        columns.flexuralDeflectionMeters.assign(count, 0.0);
    }
    columns.elevationMeters.resize(count, 0.0);
    if (count == 0U) {
        return;
    }

    constexpr double inverseBasaltDensity = 1.0 / referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double inverseFelsicDensity = 1.0 / referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double inverseIronDensity = 1.0 / referenceIronDensityKilogramsPerCubicMeter;
    constexpr double inverseCarbonateDensity = 1.0 / carbonateRockDensityKilogramsPerCubicMeter;
    constexpr double inverseWaterDensity = 1.0 / referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double inverseMantleDensity = 1.0 / referenceMantleDensityKilogramsPerCubicMeter;
    const double basaltBuoyancyFactor =
        (referenceMantleDensityKilogramsPerCubicMeter - referenceBasaltDensityKilogramsPerCubicMeter) /
        referenceMantleDensityKilogramsPerCubicMeter;
    const double felsicBuoyancyFactor =
        (referenceMantleDensityKilogramsPerCubicMeter - referenceFelsicDensityKilogramsPerCubicMeter) /
        referenceMantleDensityKilogramsPerCubicMeter;
    const double ironBuoyancyFactor =
        (referenceMantleDensityKilogramsPerCubicMeter - referenceIronDensityKilogramsPerCubicMeter) /
        referenceMantleDensityKilogramsPerCubicMeter;
    const double carbonateBuoyancyFactor =
        (referenceMantleDensityKilogramsPerCubicMeter - carbonateRockDensityKilogramsPerCubicMeter) /
        referenceMantleDensityKilogramsPerCubicMeter;
    const double keelBuoyancyFactor =
        cratonicKeelDensityDeficitKilogramsPerCubicMeter / referenceMantleDensityKilogramsPerCubicMeter;
    const double waterLoadFactor =
        referenceWaterDensityKilogramsPerCubicMeter / referenceMantleDensityKilogramsPerCubicMeter;

    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = computeDeterministicChunkCount(count, chunkSize);
    std::array<double, deterministicStackChunkCapacity> stackWeightedMantleTemperature{};
    std::array<double, deterministicStackChunkCapacity> stackSolidAngle{};
    std::array<double, deterministicStackChunkCapacity> stackWeightedElevation{};
    std::vector<double> heapWeightedMantleTemperature;
    std::vector<double> heapSolidAngle;
    std::vector<double> heapWeightedElevation;
    double* chunkWeightedMantleTemperature = stackWeightedMantleTemperature.data();
    double* chunkSolidAngle = stackSolidAngle.data();
    double* chunkWeightedElevation = stackWeightedElevation.data();
    if (chunkCount > deterministicStackChunkCapacity) {
        heapWeightedMantleTemperature.assign(chunkCount, 0.0);
        heapSolidAngle.assign(chunkCount, 0.0);
        heapWeightedElevation.assign(chunkCount, 0.0);
        chunkWeightedMantleTemperature = heapWeightedMantleTemperature.data();
        chunkSolidAngle = heapSolidAngle.data();
        chunkWeightedElevation = heapWeightedElevation.data();
    }

    dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWeightedTemperature{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                world::accumulate(localWeightedTemperature, solidAngle * columns.mantleTemperatureKelvin[columnIndex]);
                world::accumulate(localSolidAngle, solidAngle);
            }
            chunkWeightedMantleTemperature[chunkIndex] = world::combined(localWeightedTemperature);
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
        });
    const double totalSolidAngle = sumDeterministicChunkTotals(std::span<const double>(chunkSolidAngle, chunkCount));
    const double referenceMantleTemperatureKelvin =
        totalSolidAngle > 0.0
            ? (sumDeterministicChunkTotals(std::span<const double>(chunkWeightedMantleTemperature, chunkCount)) /
               totalSolidAngle)
            : 1600.0;

    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == count;
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();
    dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWeightedElevation{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double inverseArea = hasInverseAreas ? inverseAreas[columnIndex]
                                                           : (grid.cellAreasSquareMeters[columnIndex] > 0.0
                                                                  ? (1.0 / grid.cellAreasSquareMeters[columnIndex])
                                                                  : 0.0);
                const double basaltThickness =
                    columns.basaltMassKilograms[columnIndex] * inverseArea * inverseBasaltDensity;
                const double felsicThickness =
                    columns.felsicMassKilograms[columnIndex] * inverseArea * inverseFelsicDensity;
                const double ironThickness =
                    columns.surfaceIronMassKilograms[columnIndex] * inverseArea * inverseIronDensity;
                const double rawWaterThickness =
                    columns.waterMassKilograms[columnIndex] * inverseArea * inverseWaterDensity;
                // When preserving active flexural deflection, subtract flexural trench infill / forebulge displacement
                // from water depth so water inside a submarine flexed trench is never double-counted into local Airy
                // isostasy (Watts 2001 Ch. 3).
                const double effectiveWaterThickness =
                    (preserveFlexuralDeflection && rawWaterThickness > 0.0)
                        ? std::max(0.0, rawWaterThickness + columns.flexuralDeflectionMeters[columnIndex])
                        : rawWaterThickness;
                // Solid CaCO3 rock (Morse & Mackenzie 1990; rho = 2710 kg/m^3, M_CaCO3/M_CO2 = 100.09/44.01) adds
                // buoyant bedrock height +(1 - rho_CaCO3 / rho_m) * h_CaCO3 identically to basalt/felsic (Turcotte &
                // Schubert 2014 Ch. 2), whereas grounded continental ice (waterMass == 0) sits above elevationMeters
                // and depresses subglacial bedrock by -(mass_ice / (area * rho_m)).
                const double carbonateThickness =
                    std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) *
                    stoichiometricCarbonateMassPerCarbonDioxideMass * inverseArea * inverseCarbonateDensity;
                const double continentalIceMassKilograms =
                    columns.waterMassKilograms[columnIndex] > 0.0
                        ? 0.0
                        : std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]);
                const double continentalIceDepressionMeters =
                    continentalIceMassKilograms * inverseArea * inverseMantleDensity;
                columns.basaltThicknessMeters[columnIndex] = basaltThickness;
                columns.felsicThicknessMeters[columnIndex] = felsicThickness;

                // Vertical Pratt buoyancy integrates down to the upper-asthenosphere compensation depth Z_c = 250 km
                // (capturing +/-0.5-1.5 km dynamic plume swells; Hager 1984; Hoggard et al. 2016), whereas horizontal
                // plate membrane GPE in ColumnIsostasy.hpp integrates strictly over the load-bearing lithosphere
                // [0, H_L]:
                //   h_th = +alpha_V * Z_c * (T_m - T_ref) - 0.5 * alpha_V * H_L * max(0, T_m - T_surf)
                // Guarantees dh_th/dT_m = alpha_V * (Z_c - 0.5 * H_L) > 0 everywhere (hot mantle always floats higher).
                // Under Jordan's (1978) Isopycnic Hypothesis (matching ColumnIsostasy.hpp), depleted sub-Moho cratonic
                // keels neutralize negative conductive-lid thermal subsidence without artificially levitating
                // continents.
                const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
                const double crustThickness =
                    std::max(0.0, basaltThickness) + std::max(0.0, felsicThickness) + std::max(0.0, ironThickness);
                const auto lithosphereGeometry = computeColumnLithosphereGeometryForCrustThickness(
                    columns, static_cast<std::uint32_t>(columnIndex), crustThickness);
                const double lithosphereThickness = lithosphereGeometry.thermalLithosphereThicknessMeters;
                const double coolingContrastKelvin =
                    std::max(0.0, mantleTemperature - columns.surfaceTemperatureKelvin[columnIndex]);
                const double plumeThermalElevationMeters = mantleThermalExpansionCoefficientPerKelvin *
                                                           isostaticCompensationDepthMeters *
                                                           (mantleTemperature - referenceMantleTemperatureKelvin);
                const double thermalLidSubsidenceMeters =
                    0.5 * mantleThermalExpansionCoefficientPerKelvin * coolingContrastKelvin * lithosphereThickness;
                const double effectiveKeelDepthMeters = lithosphereGeometry.effectiveSubMohoKeelThicknessMeters;
                const double rawKeelUpliftMeters = keelBuoyancyFactor * effectiveKeelDepthMeters;
                const double netThermalLidSubsidenceMeters =
                    (thermalLidSubsidenceMeters > 0.0 && rawKeelUpliftMeters > 0.0)
                        ? smoothExcessAboveThreshold(thermalLidSubsidenceMeters, rawKeelUpliftMeters,
                                                     0.05 * thermalLidSubsidenceMeters)
                        : thermalLidSubsidenceMeters;

                const double rawElevationMeters =
                    basaltBuoyancyFactor * basaltThickness + felsicBuoyancyFactor * felsicThickness +
                    ironBuoyancyFactor * ironThickness + carbonateBuoyancyFactor * carbonateThickness +
                    plumeThermalElevationMeters - netThermalLidSubsidenceMeters -
                    waterLoadFactor * effectiveWaterThickness - continentalIceDepressionMeters;
                columns.elevationMeters[columnIndex] = rawElevationMeters;

                world::accumulate(localWeightedElevation,
                                  grid.cellSolidAnglesSteradians[columnIndex] * rawElevationMeters);
            }
            chunkWeightedElevation[chunkIndex] = world::combined(localWeightedElevation);
        });

    const double meanElevationMeters =
        totalSolidAngle > 0.0
            ? (sumDeterministicChunkTotals(std::span<const double>(chunkWeightedElevation, chunkCount)) /
               totalSolidAngle)
            : 0.0;
    dispatchDeterministicChunks(count, chunkSize, workQueue,
                                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                                        if (preserveFlexuralDeflection) {
                                            columns.elevationMeters[columnIndex] =
                                                (columns.elevationMeters[columnIndex] - meanElevationMeters) +
                                                columns.flexuralDeflectionMeters[columnIndex];
                                        } else {
                                            columns.elevationMeters[columnIndex] -= meanElevationMeters;
                                        }
                                    }
                                });
}

} // namespace

void computeColumnIsostasy(PlanetColumns& columns, core::WorkQueue* workQueue) {
    computeColumnIsostasyInternal(columns, workQueue, false);
}

void refreshColumnIsostasyPreservingFlexure(PlanetColumns& columns, core::WorkQueue* workQueue) {
    computeColumnIsostasyInternal(columns, workQueue, true);
}

void refreshColumnCrustalThicknesses(PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (!columns.grid) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t count = grid.totalCellCount;
    columns.basaltThicknessMeters.resize(count, 0.0);
    columns.felsicThicknessMeters.resize(count, 0.0);
    if (count == 0U) {
        return;
    }
    constexpr double inverseBasaltDensity = 1.0 / referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double inverseFelsicDensity = 1.0 / referenceFelsicDensityKilogramsPerCubicMeter;
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(count);
    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == count;
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();
    dispatchDeterministicChunks(
        count, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double inverseArea = hasInverseAreas ? inverseAreas[columnIndex]
                                                           : (grid.cellAreasSquareMeters[columnIndex] > 0.0
                                                                  ? (1.0 / grid.cellAreasSquareMeters[columnIndex])
                                                                  : 0.0);
                columns.basaltThicknessMeters[columnIndex] =
                    columns.basaltMassKilograms[columnIndex] * inverseArea * inverseBasaltDensity;
                columns.felsicThicknessMeters[columnIndex] =
                    columns.felsicMassKilograms[columnIndex] * inverseArea * inverseFelsicDensity;
            }
        });
}

} // namespace derivean::simulation::planetColumns
