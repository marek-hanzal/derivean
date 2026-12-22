// Cohesive atmosphere-to-column surface coupling owner (593 lines): computes deterministic parallel global surface
// summaries (temperature, crust capacity, melt, land/seafloor fraction, basal heat flux) and applies exact mass/energy-
// conserving silicate vapor condensation/vaporization and atmospheric/mantle thermal exchange across Voronoi columns.
#pragma once

#include "column-atmosphere/schema/GlobalColumnSurfaceSummary.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::columnAtmosphere {

struct ColumnCrustThermalCapacity {
    double heatCapacityJoulesPerKelvin = 0.0;
    double minimumRetainedEnergyJoules = 0.0;
};

[[nodiscard]] inline ColumnCrustThermalCapacity computeColumnCrustThermalCapacity(
    const planetColumns::PlanetColumns& columns, std::size_t index) noexcept {
    const double basaltMass = columns.basaltMassKilograms[index];
    const double felsicMass = columns.felsicMassKilograms[index];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[index];
    const double crustMass = basaltMass + felsicMass + surfaceIronMass;
    if (!(crustMass > 0.0)) {
        return {};
    }
    const double felsicFraction = std::clamp(felsicMass / crustMass, 0.0, 1.0);
    const double ironFraction = std::clamp(surfaceIronMass / crustMass, 0.0, 1.0);
    const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
    const double crustTemperature = columns.crustTemperatureKelvin[index];
    const double meltingSpan = std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
    const double effectiveSpecificHeat =
        (crustTemperature > phase.solidusTemperatureKelvin && crustTemperature < phase.liquidusTemperatureKelvin)
            ? (phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / meltingSpan)
            : phase.specificHeatJoulesPerKilogramKelvin;
    return ColumnCrustThermalCapacity{
        .heatCapacityJoulesPerKelvin = crustMass * effectiveSpecificHeat,
        .minimumRetainedEnergyJoules = crustMass * phase.specificHeatJoulesPerKilogramKelvin *
                                       material::cosmicMicrowaveBackgroundTemperatureKelvin,
    };
}

namespace detail {

struct SurfaceTotalsSample {
    double solidAngle = 0.0;
    double area = 0.0;
    double mantleMass = 0.0;
    double mantleEnergy = 0.0;
    double basaltMass = 0.0;
    double crustEnergy = 0.0;
    double crustHeatCapacity = 0.0;
    double weightedSurfaceTemperature = 0.0;
    double weightedCrustTemperature = 0.0;
    double weightedMantleTemperature = 0.0;
    double weightedLiquidFraction = 0.0;
    double weightedAlbedo = 0.0;
    double weightedEmissivity = 0.0;
    double weightedBasalHeatFlux = 0.0;
    double continentalSolidAngle = 0.0;
};

struct SurfaceTotalsAccumulator {
    world::CompensatedSum solidAngle{};
    world::CompensatedSum area{};
    world::CompensatedSum mantleMass{};
    world::CompensatedSum mantleEnergy{};
    world::CompensatedSum basaltMass{};
    world::CompensatedSum crustEnergy{};
    world::CompensatedSum crustHeatCapacity{};
    world::CompensatedSum weightedSurfaceTemperature{};
    world::CompensatedSum weightedCrustTemperature{};
    world::CompensatedSum weightedMantleTemperature{};
    world::CompensatedSum weightedLiquidFraction{};
    world::CompensatedSum weightedAlbedo{};
    world::CompensatedSum weightedEmissivity{};
    world::CompensatedSum weightedBasalHeatFlux{};
    world::CompensatedSum continentalSolidAngle{};
};

inline void accumulateSurfaceTotals(SurfaceTotalsAccumulator& accumulator, const SurfaceTotalsSample& sample) noexcept {
    world::accumulate(accumulator.solidAngle, sample.solidAngle);
    world::accumulate(accumulator.area, sample.area);
    world::accumulate(accumulator.mantleMass, sample.mantleMass);
    world::accumulate(accumulator.mantleEnergy, sample.mantleEnergy);
    world::accumulate(accumulator.basaltMass, sample.basaltMass);
    world::accumulate(accumulator.crustEnergy, sample.crustEnergy);
    world::accumulate(accumulator.crustHeatCapacity, sample.crustHeatCapacity);
    world::accumulate(accumulator.weightedSurfaceTemperature, sample.weightedSurfaceTemperature);
    world::accumulate(accumulator.weightedCrustTemperature, sample.weightedCrustTemperature);
    world::accumulate(accumulator.weightedMantleTemperature, sample.weightedMantleTemperature);
    world::accumulate(accumulator.weightedLiquidFraction, sample.weightedLiquidFraction);
    world::accumulate(accumulator.weightedAlbedo, sample.weightedAlbedo);
    world::accumulate(accumulator.weightedEmissivity, sample.weightedEmissivity);
    world::accumulate(accumulator.weightedBasalHeatFlux, sample.weightedBasalHeatFlux);
    world::accumulate(accumulator.continentalSolidAngle, sample.continentalSolidAngle);
}

[[nodiscard]] inline SurfaceTotalsSample combineSurfaceTotals(const SurfaceTotalsAccumulator& accumulator) noexcept {
    return SurfaceTotalsSample{
        .solidAngle = world::combined(accumulator.solidAngle),
        .area = world::combined(accumulator.area),
        .mantleMass = world::combined(accumulator.mantleMass),
        .mantleEnergy = world::combined(accumulator.mantleEnergy),
        .basaltMass = world::combined(accumulator.basaltMass),
        .crustEnergy = world::combined(accumulator.crustEnergy),
        .crustHeatCapacity = world::combined(accumulator.crustHeatCapacity),
        .weightedSurfaceTemperature = world::combined(accumulator.weightedSurfaceTemperature),
        .weightedCrustTemperature = world::combined(accumulator.weightedCrustTemperature),
        .weightedMantleTemperature = world::combined(accumulator.weightedMantleTemperature),
        .weightedLiquidFraction = world::combined(accumulator.weightedLiquidFraction),
        .weightedAlbedo = world::combined(accumulator.weightedAlbedo),
        .weightedEmissivity = world::combined(accumulator.weightedEmissivity),
        .weightedBasalHeatFlux = world::combined(accumulator.weightedBasalHeatFlux),
        .continentalSolidAngle = world::combined(accumulator.continentalSolidAngle),
    };
}

} // namespace detail

[[nodiscard]] inline GlobalColumnSurfaceSummary summarizeGlobalSurfaceColumns(
    const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    const std::uint32_t count = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);

    std::array<detail::SurfaceTotalsSample, planetColumns::deterministicStackChunkCapacity> stackChunks{};
    std::vector<detail::SurfaceTotalsSample> heapChunks;
    detail::SurfaceTotalsSample* chunkTotals = stackChunks.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapChunks.resize(chunkCount);
        chunkTotals = heapChunks.data();
    }

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            detail::SurfaceTotalsAccumulator chunkAccumulator{};

            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double solidAngle = grid.cellSolidAnglesSteradians[index];
                const double basaltMass = columns.basaltMassKilograms[index];
                const double felsicMass = columns.felsicMassKilograms[index];
                const double surfaceIronMass = columns.surfaceIronMassKilograms[index];
                const double crustMass = basaltMass + felsicMass + surfaceIronMass;
                const double felsicFraction = crustMass > 0.0 ? std::clamp(felsicMass / crustMass, 0.0, 1.0) : 0.0;
                const double ironFraction = crustMass > 0.0 ? std::clamp(surfaceIronMass / crustMass, 0.0, 1.0) : 0.0;
                const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
                const double bareAlbedo = basaltFraction * thermodynamics::basaltEquationOfState.surfaceBondAlbedo +
                                          felsicFraction * thermodynamics::felsicEquationOfState.surfaceBondAlbedo +
                                          ironFraction * thermodynamics::ironEquationOfState.surfaceBondAlbedo;
                const double emissivity =
                    basaltFraction * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                    felsicFraction * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity +
                    ironFraction * thermodynamics::ironEquationOfState.surfaceThermalEmissivity;
                const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
                const double crustTemperature = columns.crustTemperatureKelvin[index];
                const double meltingSpan =
                    std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
                const double effectiveSpecificHeat =
                    (crustTemperature > phase.solidusTemperatureKelvin &&
                     crustTemperature < phase.liquidusTemperatureKelvin)
                        ? (phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / meltingSpan)
                        : phase.specificHeatJoulesPerKilogramKelvin;
                // Continental silicate weathering scales with emerged felsic crust fraction (>= 3..12 km felsic).
                const double landWeight =
                    math::evaluateSmoothStep(3000.0, 12000.0, columns.felsicThicknessMeters[index]);

                detail::accumulateSurfaceTotals(
                    chunkAccumulator,
                    detail::SurfaceTotalsSample{
                        .solidAngle = solidAngle,
                        .area = grid.cellAreasSquareMeters[index],
                        .mantleMass = columns.mantleMassKilograms[index],
                        .mantleEnergy = columns.mantleInternalEnergyJoules[index],
                        .basaltMass = basaltMass,
                        .crustEnergy = columns.crustInternalEnergyJoules[index],
                        .crustHeatCapacity = crustMass * effectiveSpecificHeat,
                        .weightedSurfaceTemperature = solidAngle * columns.surfaceTemperatureKelvin[index],
                        .weightedCrustTemperature = solidAngle * crustTemperature,
                        .weightedMantleTemperature = solidAngle * columns.mantleTemperatureKelvin[index],
                        .weightedLiquidFraction = solidAngle * columns.surfaceLiquidFraction[index],
                        .weightedAlbedo = solidAngle * bareAlbedo,
                        .weightedEmissivity = solidAngle * emissivity,
                        .weightedBasalHeatFlux = solidAngle * columns.basalHeatFluxWattsPerSquareMeter[index],
                        .continentalSolidAngle = solidAngle * landWeight,
                    });
            }

            chunkTotals[chunkIndex] = detail::combineSurfaceTotals(chunkAccumulator);
        });

    detail::SurfaceTotalsAccumulator globalAccumulator{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        detail::accumulateSurfaceTotals(globalAccumulator, chunkTotals[chunkIndex]);
    }
    const detail::SurfaceTotalsSample globalTotals = detail::combineSurfaceTotals(globalAccumulator);

    GlobalColumnSurfaceSummary summary{};
    summary.totalSolidAngle = std::max(globalTotals.solidAngle, 1.0e-12);
    summary.totalSurfaceAreaSquareMeters = std::max(globalTotals.area, 1.0);
    summary.totalMantleMassKilograms = globalTotals.mantleMass;
    summary.totalMantleEnergyJoules = globalTotals.mantleEnergy;
    summary.totalBasaltMassKilograms = globalTotals.basaltMass;
    summary.totalCrustEnergyJoules = globalTotals.crustEnergy;
    summary.totalCrustHeatCapacityJoulesPerKelvin = globalTotals.crustHeatCapacity;
    summary.meanSurfaceTemperatureKelvin = globalTotals.weightedSurfaceTemperature / summary.totalSolidAngle;
    summary.meanCrustTemperatureKelvin = globalTotals.weightedCrustTemperature / summary.totalSolidAngle;
    summary.meanMantleTemperatureKelvin = globalTotals.weightedMantleTemperature / summary.totalSolidAngle;
    summary.meanSurfaceLiquidFraction =
        std::clamp(globalTotals.weightedLiquidFraction / summary.totalSolidAngle, 0.0, 1.0);
    summary.meanBareBondAlbedo = std::clamp(globalTotals.weightedAlbedo / summary.totalSolidAngle, 0.0, 0.9);
    summary.meanSurfaceThermalEmissivity =
        std::clamp(globalTotals.weightedEmissivity / summary.totalSolidAngle, 0.1, 1.0);
    summary.meanBasalHeatFluxWattsPerSquareMeter = globalTotals.weightedBasalHeatFlux / summary.totalSolidAngle;
    summary.continentalAreaFraction =
        std::clamp(globalTotals.continentalSolidAngle / summary.totalSolidAngle, 0.0, 1.0);
    return summary;
}

// Conservatively deposits or withdraws global basalt mass [kg] (positive = silicate rain onto crust; negative =
// silicate vaporization from crust) and returns the exact signed mass actually applied across all columns.
inline double transferGlobalCrustBasaltMass(planetColumns::PlanetColumns& columns,
                                            double signedBasaltMassDeltaKilograms, double totalSolidAngle,
                                            double totalBasaltMassKilograms, core::WorkQueue* workQueue) {
    if (std::abs(signedBasaltMassDeltaKilograms) <= 0.0) {
        return 0.0;
    }
    const std::uint32_t count = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    std::array<double, planetColumns::deterministicStackChunkCapacity> stackAppliedMass{};
    std::vector<double> heapAppliedMass;
    double* chunkAppliedMass = stackAppliedMass.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapAppliedMass.assign(chunkCount, 0.0);
        chunkAppliedMass = heapAppliedMass.data();
    }

    if (signedBasaltMassDeltaKilograms > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            count, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum applied{};
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double share = grid.cellSolidAnglesSteradians[index] / totalSolidAngle;
                    const double deposit = signedBasaltMassDeltaKilograms * share;
                    columns.basaltMassKilograms[index] += deposit;
                    world::accumulate(applied, deposit);
                }
                chunkAppliedMass[chunkIndex] = world::combined(applied);
            });
        return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkAppliedMass, chunkCount));
    }

    const double requestedRemoval = -signedBasaltMassDeltaKilograms;
    if (!(totalBasaltMassKilograms > 0.0)) {
        return 0.0;
    }
    const double removalFraction = std::clamp(requestedRemoval / totalBasaltMassKilograms, 0.0, 0.50);
    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum removed{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double take = columns.basaltMassKilograms[index] * removalFraction;
                columns.basaltMassKilograms[index] -= take;
                world::accumulate(removed, take);
            }
            chunkAppliedMass[chunkIndex] = world::combined(removed);
        });
    return -planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkAppliedMass, chunkCount));
}

inline void refreshColumnCrustTemperatureAfterEnergyTransfer(planetColumns::PlanetColumns& columns, std::size_t index,
                                                             double previousCrustTemperature) noexcept {
    const double crustMass = columns.basaltMassKilograms[index] + columns.felsicMassKilograms[index] +
                             columns.surfaceIronMassKilograms[index];
    if (!(crustMass > 0.0)) {
        return;
    }
    const double felsicFraction = std::clamp(columns.felsicMassKilograms[index] / crustMass, 0.0, 1.0);
    const double ironFraction = std::clamp(columns.surfaceIronMassKilograms[index] / crustMass, 0.0, 1.0);
    const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
    const auto inverted = planetColumns::invertCrustSpecificEnthalpyWithProperties(
        columns.crustInternalEnergyJoules[index] / crustMass, phase);
    columns.crustTemperatureKelvin[index] = inverted.temperatureKelvin;
    columns.surfaceLiquidFraction[index] = inverted.liquidFraction;
    // Couple surface skin temperature directly to surface atmospheric phase/sensible enthalpy exchange even on solid
    // crust (phi == 0) so condensing steam and silicate rain genuinely buffer surfaceTemperatureKelvin along their
    // Clausius-Clapeyron saturation curves instead of dumping latent heat silently into deep solid crust.
    const double deltaTemperature = inverted.temperatureKelvin - previousCrustTemperature;
    columns.surfaceTemperatureKelvin[index] = std::max(material::cosmicMicrowaveBackgroundTemperatureKelvin,
                                                       columns.surfaceTemperatureKelvin[index] + deltaTemperature);
}

[[nodiscard]] inline double computeAvailableColumnCrustWithdrawalJoules(
    const planetColumns::PlanetColumns& columns, std::size_t index,
    const ColumnCrustThermalCapacity& columnCapacity) noexcept {
    if (!(columnCapacity.heatCapacityJoulesPerKelvin > 0.0)) {
        return 0.0;
    }
    return std::max(0.0, columns.crustInternalEnergyJoules[index] - columnCapacity.minimumRetainedEnergyJoules);
}

template <typename EvaluateColumnValue>
[[nodiscard]] inline double sumDeterministicColumnValues(std::uint32_t count, std::size_t chunkSize,
                                                         double* chunkScratch, std::size_t chunkCount,
                                                         core::WorkQueue* workQueue,
                                                         EvaluateColumnValue&& evaluateValue) {
    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum chunkSum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                world::accumulate(chunkSum, evaluateValue(index));
            }
            chunkScratch[chunkIndex] = world::combined(chunkSum);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
}

template <typename EvaluateSignedColumnDelta>
inline double applyGlobalCrustEnergyDeltas(planetColumns::PlanetColumns& columns, std::size_t chunkSize,
                                           double* chunkScratch, std::size_t chunkCount, core::WorkQueue* workQueue,
                                           EvaluateSignedColumnDelta&& evaluateSignedDelta) {
    const std::uint32_t count = columns.columnCount();
    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum transferred{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double signedDelta = evaluateSignedDelta(index);
                if (signedDelta != 0.0) {
                    const double previousCrustTemperature = columns.crustTemperatureKelvin[index];
                    columns.crustInternalEnergyJoules[index] += signedDelta;
                    refreshColumnCrustTemperatureAfterEnergyTransfer(columns, index, previousCrustTemperature);
                    world::accumulate(transferred, signedDelta);
                }
            }
            chunkScratch[chunkIndex] = world::combined(transferred);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
}

// Conservatively transfers signed thermal/latent energy [J] from volatile/atmosphere reservoir into crustal columns
// (positive = heat deposited into crust; negative = heat drawn from crust) strictly proportional to each column's
// effective crust heat capacity (uniform Delta T = Delta E / C_total across heterogeneous continents, oceans, and thin
// excavated basins, preventing Second-Law local overheating and continent-to-rift thermal ratcheting). Negative
// withdrawals clamp safely to each column's available internal energy above the cosmic microwave background floor with
// exact deterministic remainder redistribution and bitwise 1T == NT parity.
inline double transferGlobalCrustThermalEnergy(planetColumns::PlanetColumns& columns,
                                               double signedEnergyIntoCrustJoules,
                                               core::WorkQueue* workQueue = nullptr) {
    if (!std::isfinite(signedEnergyIntoCrustJoules) || std::abs(signedEnergyIntoCrustJoules) <= 0.0) {
        return 0.0;
    }
    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        return 0.0;
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    std::array<double, planetColumns::deterministicStackChunkCapacity> stackChunkScratch{};
    std::vector<double> heapChunkScratch;
    double* chunkScratch = stackChunkScratch.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapChunkScratch.assign(chunkCount, 0.0);
        chunkScratch = heapChunkScratch.data();
    }

    if (signedEnergyIntoCrustJoules > 0.0) {
        const double totalHeatCapacity = sumDeterministicColumnValues(
            count, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                return computeColumnCrustThermalCapacity(columns, index).heatCapacityJoulesPerKelvin;
            });
        if (!(totalHeatCapacity > 0.0)) {
            return 0.0;
        }
        return applyGlobalCrustEnergyDeltas(
            columns, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const double columnHeatCapacity =
                    computeColumnCrustThermalCapacity(columns, index).heatCapacityJoulesPerKelvin;
                return columnHeatCapacity > 0.0
                           ? (signedEnergyIntoCrustJoules * (columnHeatCapacity / totalHeatCapacity))
                           : 0.0;
            });
    }

    const double requestedWithdrawal = -signedEnergyIntoCrustJoules;

    struct WithdrawalChunkSummary {
        double activeHeatCapacity = 0.0;
        double availableEnergy = 0.0;
        double minimumAvailablePerCapacity = std::numeric_limits<double>::infinity();
    };

    std::array<WithdrawalChunkSummary, planetColumns::deterministicStackChunkCapacity> stackSummary{};
    std::vector<WithdrawalChunkSummary> heapSummary;
    WithdrawalChunkSummary* chunkSummary = stackSummary.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapSummary.resize(chunkCount);
        chunkSummary = heapSummary.data();
    }

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum activeCapacitySum{};
            world::CompensatedSum availableEnergySum{};
            double minimumRatio = std::numeric_limits<double>::infinity();
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
                world::accumulate(availableEnergySum, availableEnergy);
                if (availableEnergy > 0.0) {
                    world::accumulate(activeCapacitySum, columnCapacity.heatCapacityJoulesPerKelvin);
                    minimumRatio = std::min(minimumRatio, availableEnergy / columnCapacity.heatCapacityJoulesPerKelvin);
                }
            }
            chunkSummary[chunkIndex] = WithdrawalChunkSummary{
                .activeHeatCapacity = world::combined(activeCapacitySum),
                .availableEnergy = world::combined(availableEnergySum),
                .minimumAvailablePerCapacity = minimumRatio,
            };
        });

    world::CompensatedSum totalActiveCapacitySum{};
    world::CompensatedSum totalAvailableEnergySum{};
    double globalMinimumRatio = std::numeric_limits<double>::infinity();
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalActiveCapacitySum, chunkSummary[chunkIndex].activeHeatCapacity);
        world::accumulate(totalAvailableEnergySum, chunkSummary[chunkIndex].availableEnergy);
        globalMinimumRatio = std::min(globalMinimumRatio, chunkSummary[chunkIndex].minimumAvailablePerCapacity);
    }
    const double totalActiveCapacity = world::combined(totalActiveCapacitySum);
    const double totalAvailableEnergy = world::combined(totalAvailableEnergySum);
    if (!(totalActiveCapacity > 0.0) || !(totalAvailableEnergy > 0.0)) {
        return 0.0;
    }

    if (requestedWithdrawal >= totalAvailableEnergy) {
        return applyGlobalCrustEnergyDeltas(
            columns, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                return -computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
            });
    }

    if ((requestedWithdrawal / totalActiveCapacity) <= globalMinimumRatio * (1.0 - 1.0e-12)) {
        return applyGlobalCrustEnergyDeltas(
            columns, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
                if (!(availableEnergy > 0.0)) {
                    return 0.0;
                }
                const double share = columnCapacity.heatCapacityJoulesPerKelvin / totalActiveCapacity;
                return -std::clamp(requestedWithdrawal * share, 0.0, availableEnergy);
            });
    }

    // Water-filling remainder redistribution when one or more cold columns clamp at their CMB internal energy floor.
    std::vector<double> columnWithdrawnEnergy(count, 0.0);
    double remainingWithdrawal = requestedWithdrawal;
    for (int redistributionPass = 0; redistributionPass < 32; ++redistributionPass) {
        if (!(remainingWithdrawal > 1.0e-15 * requestedWithdrawal)) {
            break;
        }
        const double passActiveCapacity = sumDeterministicColumnValues(
            count, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
                return (availableEnergy - columnWithdrawnEnergy[index] > 1.0e-15 * std::max(availableEnergy, 1.0))
                           ? columnCapacity.heatCapacityJoulesPerKelvin
                           : 0.0;
            });
        if (!(passActiveCapacity > 0.0)) {
            break;
        }
        const double totalPassTaken = sumDeterministicColumnValues(
            count, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t index) noexcept {
                const ColumnCrustThermalCapacity columnCapacity = computeColumnCrustThermalCapacity(columns, index);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, index, columnCapacity);
                const double remainingAvailable = std::max(0.0, availableEnergy - columnWithdrawnEnergy[index]);
                if (!(remainingAvailable > 1.0e-15 * std::max(availableEnergy, 1.0))) {
                    return 0.0;
                }
                const double desiredTake =
                    remainingWithdrawal * (columnCapacity.heatCapacityJoulesPerKelvin / passActiveCapacity);
                const double actualTake = std::min(desiredTake, remainingAvailable);
                columnWithdrawnEnergy[index] += actualTake;
                return actualTake;
            });
        if (!(totalPassTaken > 0.0)) {
            break;
        }
        remainingWithdrawal = std::max(0.0, remainingWithdrawal - totalPassTaken);
    }

    return applyGlobalCrustEnergyDeltas(columns, chunkSize, chunkScratch, chunkCount, workQueue,
                                        [&](std::size_t index) noexcept {
                                            return -columnWithdrawnEnergy[index];
                                        });
}

inline void refreshColumnMantleTemperatureAfterEnergyTransfer(planetColumns::PlanetColumns& columns,
                                                              std::size_t index) noexcept {
    const double mantleMass = columns.mantleMassKilograms[index];
    if (mantleMass > 0.0) {
        columns.mantleTemperatureKelvin[index] = std::max(
            1.0, planetColumns::invertMantleSpecificEnthalpy(columns.mantleInternalEnergyJoules[index] / mantleMass)
                     .temperatureKelvin);
    }
}

// Conservatively transfers signed thermal/exsolution energy [J] from mantle-dissolved volatile reservoirs into mantle
// columns (positive = heat deposited into mantle; negative = heat drawn from mantle) and re-inverts mantle temperature
// with 3 GPa fusion latent heat.
inline double transferGlobalMantleThermalEnergy(planetColumns::PlanetColumns& columns,
                                                double signedEnergyIntoMantleJoules, double totalSolidAngle,
                                                double totalMantleEnergyJoules, core::WorkQueue* workQueue) {
    if (std::abs(signedEnergyIntoMantleJoules) <= 0.0) {
        return 0.0;
    }
    const std::uint32_t count = columns.columnCount();
    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    std::array<double, planetColumns::deterministicStackChunkCapacity> stackTransferred{};
    std::vector<double> heapTransferred;
    double* chunkTransferred = stackTransferred.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapTransferred.assign(chunkCount, 0.0);
        chunkTransferred = heapTransferred.data();
    }

    if (signedEnergyIntoMantleJoules > 0.0) {
        planetColumns::dispatchDeterministicChunks(
            count, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum transferred{};
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double share = grid.cellSolidAnglesSteradians[index] / totalSolidAngle;
                    const double increment = signedEnergyIntoMantleJoules * share;
                    columns.mantleInternalEnergyJoules[index] += increment;
                    refreshColumnMantleTemperatureAfterEnergyTransfer(columns, index);
                    world::accumulate(transferred, increment);
                }
                chunkTransferred[chunkIndex] = world::combined(transferred);
            });
        return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkTransferred, chunkCount));
    }

    const double requestedWithdrawal = -signedEnergyIntoMantleJoules;
    if (!(totalMantleEnergyJoules > 0.0)) {
        return 0.0;
    }
    const double withdrawalFraction = std::clamp(requestedWithdrawal / totalMantleEnergyJoules, 0.0, 0.50);
    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum transferred{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double take = std::max(0.0, columns.mantleInternalEnergyJoules[index] * withdrawalFraction);
                columns.mantleInternalEnergyJoules[index] -= take;
                refreshColumnMantleTemperatureAfterEnergyTransfer(columns, index);
                world::accumulate(transferred, take);
            }
            chunkTransferred[chunkIndex] = world::combined(transferred);
        });
    return -planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkTransferred, chunkCount));
}

} // namespace derivean::simulation::columnAtmosphere
