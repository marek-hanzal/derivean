// Cohesive PlanetColumns conservation ledger and full state validator (~385 lines): computes exact deterministic
// chunked-compensated mass, enthalpy, and topography totals and enforces per-constituent mass/energy closure and
// finiteness invariants with bitwise 1T == NT parity.
#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::planetColumns {

PlanetColumnBalance computePlanetColumnBalance(const PlanetColumns& columns, core::WorkQueue* workQueue) noexcept {
    PlanetColumnBalance balance{};
    balance.coreMassKilograms = columns.core.massKilograms;
    balance.coreInternalEnergyJoules = columns.core.internalEnergyJoules;
    balance.cumulativeRadiatedEnergyJoules = columns.cumulativeRadiatedEnergyJoules;
    balance.cumulativeSolarInputEnergyJoules = columns.cumulativeSolarInputEnergyJoules;
    balance.cumulativeRadiogenicHeatJoules = columns.cumulativeRadiogenicHeatJoules;

    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        balance.totalMassKilograms = balance.coreMassKilograms;
        balance.totalInternalEnergyJoules = balance.coreInternalEnergyJoules;
        return balance;
    }

    struct ChunkBalanceTotals {
        double mantleMass = 0.0;
        double basaltMass = 0.0;
        double felsicMass = 0.0;
        double waterMass = 0.0;
        double mantleEnergy = 0.0;
        double crustEnergy = 0.0;
        double weightedSurfaceTemperature = 0.0;
        double weightedMantleTemperature = 0.0;
        double solidAngle = 0.0;
        double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
        double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
        double minimumElevation = std::numeric_limits<double>::infinity();
        double maximumElevation = -std::numeric_limits<double>::infinity();
    };

    const std::size_t chunkCount = computeDeterministicChunkCount(count, deterministicColumnChunkSize);
    std::vector<ChunkBalanceTotals> chunkTotals(chunkCount);
    const auto& solidAngles = columns.grid->cellSolidAnglesSteradians;

    dispatchDeterministicChunks(
        count, deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum mantleMass{};
            world::CompensatedSum basaltMass{};
            world::CompensatedSum felsicMass{};
            world::CompensatedSum waterMass{};
            world::CompensatedSum mantleEnergy{};
            world::CompensatedSum crustEnergy{};
            world::CompensatedSum weightedSurfaceTemperature{};
            world::CompensatedSum weightedMantleTemperature{};
            world::CompensatedSum solidAngleSum{};
            double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
            double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
            double minimumElevation = std::numeric_limits<double>::infinity();
            double maximumElevation = -std::numeric_limits<double>::infinity();

            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                world::accumulate(mantleMass, columns.mantleMassKilograms[columnIndex]);
                world::accumulate(basaltMass, columns.basaltMassKilograms[columnIndex]);
                world::accumulate(felsicMass, columns.felsicMassKilograms[columnIndex]);
                world::accumulate(waterMass, columns.waterMassKilograms[columnIndex]);
                world::accumulate(mantleEnergy, columns.mantleInternalEnergyJoules[columnIndex]);
                world::accumulate(crustEnergy, columns.crustInternalEnergyJoules[columnIndex]);

                const double solidAngle = solidAngles[columnIndex];
                const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
                const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
                const double elevation = columns.elevationMeters[columnIndex];
                world::accumulate(weightedSurfaceTemperature, solidAngle * surfaceTemperature);
                world::accumulate(weightedMantleTemperature, solidAngle * mantleTemperature);
                world::accumulate(solidAngleSum, solidAngle);

                minimumSurfaceTemperature = std::min(minimumSurfaceTemperature, surfaceTemperature);
                maximumSurfaceTemperature = std::max(maximumSurfaceTemperature, surfaceTemperature);
                minimumElevation = std::min(minimumElevation, elevation);
                maximumElevation = std::max(maximumElevation, elevation);
            }

            chunkTotals[chunkIndex] = ChunkBalanceTotals{
                .mantleMass = world::combined(mantleMass),
                .basaltMass = world::combined(basaltMass),
                .felsicMass = world::combined(felsicMass),
                .waterMass = world::combined(waterMass),
                .mantleEnergy = world::combined(mantleEnergy),
                .crustEnergy = world::combined(crustEnergy),
                .weightedSurfaceTemperature = world::combined(weightedSurfaceTemperature),
                .weightedMantleTemperature = world::combined(weightedMantleTemperature),
                .solidAngle = world::combined(solidAngleSum),
                .minimumSurfaceTemperature = minimumSurfaceTemperature,
                .maximumSurfaceTemperature = maximumSurfaceTemperature,
                .minimumElevation = minimumElevation,
                .maximumElevation = maximumElevation,
            };
        });

    world::CompensatedSum mantleMass{};
    world::CompensatedSum basaltMass{};
    world::CompensatedSum felsicMass{};
    world::CompensatedSum waterMass{};
    world::CompensatedSum mantleEnergy{};
    world::CompensatedSum crustEnergy{};
    world::CompensatedSum weightedSurfaceTemperature{};
    world::CompensatedSum weightedMantleTemperature{};
    world::CompensatedSum solidAngleSum{};
    double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
    double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();

    for (const auto& chunk : chunkTotals) {
        world::accumulate(mantleMass, chunk.mantleMass);
        world::accumulate(basaltMass, chunk.basaltMass);
        world::accumulate(felsicMass, chunk.felsicMass);
        world::accumulate(waterMass, chunk.waterMass);
        world::accumulate(mantleEnergy, chunk.mantleEnergy);
        world::accumulate(crustEnergy, chunk.crustEnergy);
        world::accumulate(weightedSurfaceTemperature, chunk.weightedSurfaceTemperature);
        world::accumulate(weightedMantleTemperature, chunk.weightedMantleTemperature);
        world::accumulate(solidAngleSum, chunk.solidAngle);
        minimumSurfaceTemperature = std::min(minimumSurfaceTemperature, chunk.minimumSurfaceTemperature);
        maximumSurfaceTemperature = std::max(maximumSurfaceTemperature, chunk.maximumSurfaceTemperature);
        minimumElevation = std::min(minimumElevation, chunk.minimumElevation);
        maximumElevation = std::max(maximumElevation, chunk.maximumElevation);
    }

    balance.mantleMassKilograms = world::combined(mantleMass);
    balance.basaltMassKilograms = world::combined(basaltMass);
    balance.felsicMassKilograms = world::combined(felsicMass);
    balance.waterMassKilograms = world::combined(waterMass);

    world::CompensatedSum totalMass{};
    world::accumulate(totalMass, balance.coreMassKilograms);
    world::accumulate(totalMass, balance.mantleMassKilograms);
    world::accumulate(totalMass, balance.basaltMassKilograms);
    world::accumulate(totalMass, balance.felsicMassKilograms);
    world::accumulate(totalMass, balance.waterMassKilograms);
    balance.totalMassKilograms = world::combined(totalMass);

    balance.mantleInternalEnergyJoules = world::combined(mantleEnergy);
    balance.crustInternalEnergyJoules = world::combined(crustEnergy);

    world::CompensatedSum totalEnergy{};
    world::accumulate(totalEnergy, balance.coreInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.mantleInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.crustInternalEnergyJoules);
    balance.totalInternalEnergyJoules = world::combined(totalEnergy);

    const double totalSolidAngle = world::combined(solidAngleSum);
    balance.minimumSurfaceTemperatureKelvin = minimumSurfaceTemperature;
    balance.maximumSurfaceTemperatureKelvin = maximumSurfaceTemperature;
    balance.meanSurfaceTemperatureKelvin =
        totalSolidAngle > 0.0 ? (world::combined(weightedSurfaceTemperature) / totalSolidAngle) : 0.0;
    balance.meanMantleTemperatureKelvin =
        totalSolidAngle > 0.0 ? (world::combined(weightedMantleTemperature) / totalSolidAngle) : 0.0;
    balance.minimumElevationMeters = minimumElevation;
    balance.maximumElevationMeters = maximumElevation;
    return balance;
}

world::SurfaceReference computeSurfaceReference(const PlanetColumns& columns) noexcept {
    world::SurfaceReference reference{};
    const double baseRadius = columns.parameters.referenceRadiusMeters;
    const std::uint32_t count = columns.columnCount();
    if (!(baseRadius > 0.0) || count == 0U || columns.elevationMeters.size() != count) {
        return reference;
    }

    const auto& solidAngles = columns.grid->cellSolidAnglesSteradians;
    double minimumRadius = std::numeric_limits<double>::infinity();
    double maximumRadius = -std::numeric_limits<double>::infinity();
    world::CompensatedSum weightedRadiusSum{};
    world::CompensatedSum volumeSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double radius = std::max(1.0, baseRadius + columns.elevationMeters[columnIndex]);
        const double solidAngle = solidAngles[columnIndex];
        minimumRadius = std::min(minimumRadius, radius);
        maximumRadius = std::max(maximumRadius, radius);
        world::accumulate(weightedRadiusSum, solidAngle * radius);
        world::accumulate(volumeSum, (solidAngle / 3.0) * radius * radius * radius);
        world::accumulate(solidAngleSum, solidAngle);
    }

    const double totalSolidAngle = world::combined(solidAngleSum);
    reference.minimumSurfaceRadiusMeters = minimumRadius;
    reference.maximumSurfaceRadiusMeters = maximumRadius;
    reference.meanSurfaceRadiusMeters =
        totalSolidAngle > 0.0 ? (world::combined(weightedRadiusSum) / totalSolidAngle) : baseRadius;
    reference.totalVolumeCubicMeters = world::combined(volumeSum);
    reference.equalVolumeRadiusMeters = std::cbrt((3.0 * reference.totalVolumeCubicMeters) / (4.0 * std::numbers::pi));
    return reference;
}

std::expected<void, std::string> validatePlanetColumnsState(const PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.grid->totalCellCount == 0U) {
        return std::unexpected("PlanetColumns requires a non-empty neutral VoronoiSphereGrid");
    }
    const std::size_t count = columns.grid->totalCellCount;
    const std::size_t edges = columns.grid->edges.size();
    const auto hasColumnCount = [&](const std::vector<double>& array) noexcept {
        return array.size() == count;
    };
    if (!hasColumnCount(columns.mantleMassKilograms) || !hasColumnCount(columns.mantleTemperatureKelvin) ||
        !hasColumnCount(columns.mantleInternalEnergyJoules) || !hasColumnCount(columns.surfaceTemperatureKelvin) ||
        !hasColumnCount(columns.surfaceHeatFluxWattsPerSquareMeter) ||
        !hasColumnCount(columns.basalHeatFluxWattsPerSquareMeter) ||
        !hasColumnCount(columns.lithosphereThicknessMeters) || !hasColumnCount(columns.surfaceLiquidFraction) ||
        !hasColumnCount(columns.solidificationTimeSeconds) || !hasColumnCount(columns.basaltMassKilograms) ||
        !hasColumnCount(columns.felsicMassKilograms) || !hasColumnCount(columns.cratonicKeelThicknessMeters) ||
        !hasColumnCount(columns.crustTemperatureKelvin) || !hasColumnCount(columns.crustInternalEnergyJoules) ||
        !hasColumnCount(columns.crustAgeSeconds) ||
        !hasColumnCount(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter) ||
        !hasColumnCount(columns.waterMassKilograms) || !hasColumnCount(columns.basaltThicknessMeters) ||
        !hasColumnCount(columns.felsicThicknessMeters) || !hasColumnCount(columns.flexuralDeflectionMeters) ||
        !hasColumnCount(columns.elevationMeters) || !hasColumnCount(columns.mantleVelocityEastMetersPerSecond) ||
        !hasColumnCount(columns.mantleVelocityNorthMetersPerSecond) ||
        !hasColumnCount(columns.basalTractionEastPascals) || !hasColumnCount(columns.basalTractionNorthPascals) ||
        !hasColumnCount(columns.plateVelocityEastMetersPerSecond) ||
        !hasColumnCount(columns.plateVelocityNorthMetersPerSecond) || !hasColumnCount(columns.tectonicStressPascals) ||
        !hasColumnCount(columns.strainRatePerSecond) || !hasColumnCount(columns.brittleDamage) ||
        !hasColumnCount(columns.lithosphereFabric) || !hasColumnCount(columns.slabPullLoadKilogramsPerSquareMeter) ||
        !hasColumnCount(columns.slabPullForceNewtonsPerMeter) || !hasColumnCount(columns.slabPullDirectionEast) ||
        !hasColumnCount(columns.slabPullDirectionNorth) || columns.edgeFractureTimeSeconds.size() != edges ||
        columns.edgeDamage.size() != edges) {
        return std::unexpected("PlanetColumns SoA array sizes do not match carrier grid");
    }
    if (!std::isfinite(columns.core.massKilograms) || !(columns.core.massKilograms > 0.0) ||
        !std::isfinite(columns.core.temperatureKelvin) || !(columns.core.temperatureKelvin > 0.0) ||
        !std::isfinite(columns.core.internalEnergyJoules) || !(columns.core.internalEnergyJoules >= 0.0) ||
        !std::isfinite(columns.cumulativeRadiatedEnergyJoules) ||
        !std::isfinite(columns.cumulativeSolarInputEnergyJoules) ||
        !std::isfinite(columns.cumulativeRadiogenicHeatJoules)) {
        return std::unexpected("PlanetColumns core reservoir or energy ledger is invalid");
    }

    const std::size_t columnChunkCount = computeDeterministicChunkCount(count, deterministicColumnChunkSize);
    std::vector<std::size_t> chunkFirstFailedColumn(columnChunkCount, count);
    dispatchDeterministicChunks(
        count, deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (!std::isfinite(columns.mantleMassKilograms[index]) || !(columns.mantleMassKilograms[index] > 0.0) ||
                    !std::isfinite(columns.basaltMassKilograms[index]) || columns.basaltMassKilograms[index] < 0.0 ||
                    !std::isfinite(columns.felsicMassKilograms[index]) || columns.felsicMassKilograms[index] < 0.0 ||
                    !std::isfinite(columns.waterMassKilograms[index]) || columns.waterMassKilograms[index] < 0.0 ||
                    !std::isfinite(columns.mantleTemperatureKelvin[index]) ||
                    !(columns.mantleTemperatureKelvin[index] > 0.0) ||
                    !std::isfinite(columns.crustTemperatureKelvin[index]) ||
                    !(columns.crustTemperatureKelvin[index] > 0.0) ||
                    !std::isfinite(columns.surfaceTemperatureKelvin[index]) ||
                    !(columns.surfaceTemperatureKelvin[index] > 0.0) ||
                    !std::isfinite(columns.mantleInternalEnergyJoules[index]) ||
                    !std::isfinite(columns.crustInternalEnergyJoules[index]) ||
                    !std::isfinite(columns.lithosphereThicknessMeters[index]) ||
                    !(columns.lithosphereThicknessMeters[index] > 0.0) ||
                    !std::isfinite(columns.elevationMeters[index]) ||
                    !std::isfinite(columns.cratonicKeelThicknessMeters[index]) ||
                    columns.cratonicKeelThicknessMeters[index] < 0.0 ||
                    !std::isfinite(columns.crustAgeSeconds[index]) || columns.crustAgeSeconds[index] < 0.0 ||
                    !std::isfinite(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[index]) ||
                    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[index] < 0.0 ||
                    !std::isfinite(columns.flexuralDeflectionMeters[index]) ||
                    !std::isfinite(columns.brittleDamage[index]) || columns.brittleDamage[index] < 0.0 ||
                    columns.brittleDamage[index] > maximumBrittleDamageValue ||
                    !std::isfinite(columns.lithosphereFabric[index]) || columns.lithosphereFabric[index] < -1.0 ||
                    columns.lithosphereFabric[index] > 1.0 ||
                    !std::isfinite(columns.slabPullLoadKilogramsPerSquareMeter[index]) ||
                    columns.slabPullLoadKilogramsPerSquareMeter[index] < 0.0 ||
                    !std::isfinite(columns.slabPullForceNewtonsPerMeter[index]) ||
                    columns.slabPullForceNewtonsPerMeter[index] < 0.0 ||
                    !std::isfinite(columns.plateVelocityEastMetersPerSecond[index]) ||
                    !std::isfinite(columns.plateVelocityNorthMetersPerSecond[index]) ||
                    !std::isfinite(columns.mantleVelocityEastMetersPerSecond[index]) ||
                    !std::isfinite(columns.mantleVelocityNorthMetersPerSecond[index]) ||
                    !std::isfinite(columns.surfaceLiquidFraction[index]) ||
                    columns.surfaceLiquidFraction[index] < 0.0 || columns.surfaceLiquidFraction[index] > 1.0) {
                    chunkFirstFailedColumn[chunkIndex] = index;
                    return;
                }
            }
        });
    for (const std::size_t failedIndex : chunkFirstFailedColumn) {
        if (failedIndex < count) {
            return std::unexpected(std::format("PlanetColumns validation failed at column {}", failedIndex));
        }
    }
    const std::size_t edgeChunkCount = computeDeterministicChunkCount(edges, deterministicEdgeChunkSize);
    std::vector<std::size_t> chunkFirstFailedEdge(edgeChunkCount, edges);
    dispatchDeterministicChunks(edges, deterministicEdgeChunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                                    for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                                        if (!std::isfinite(columns.edgeDamage[edgeIndex]) ||
                                            columns.edgeDamage[edgeIndex] < 0.0 ||
                                            columns.edgeDamage[edgeIndex] > maximumBrittleDamageValue) {
                                            chunkFirstFailedEdge[chunkIndex] = edgeIndex;
                                            return;
                                        }
                                    }
                                });
    for (const std::size_t failedEdge : chunkFirstFailedEdge) {
        if (failedEdge < edges) {
            return std::unexpected(std::format("PlanetColumns validation failed at edge {}", failedEdge));
        }
    }
    return {};
}

std::expected<void, std::string> verifyPlanetColumnStep(const PlanetColumns& before, const PlanetColumns& after,
                                                        core::WorkQueue* workQueue,
                                                        PlanetColumnBalance* outAfterBalance) {
    if (auto valid = validatePlanetColumnsState(after, workQueue); !valid) {
        return valid;
    }
    if (before.grid != after.grid || before.columnCount() != after.columnCount()) {
        return std::unexpected("PlanetColumns carrier grid changed across a committed step");
    }
    const auto beforeBalance = computePlanetColumnBalance(before, workQueue);
    const auto afterBalance = computePlanetColumnBalance(after, workQueue);

    // Verify conserved constituent families individually (metallic core iron, total silicates, water) plus total mass.
    const double coreDrift = std::abs(afterBalance.coreMassKilograms - beforeBalance.coreMassKilograms);
    const double beforeSilicate =
        beforeBalance.mantleMassKilograms + beforeBalance.basaltMassKilograms + beforeBalance.felsicMassKilograms;
    const double afterSilicate =
        afterBalance.mantleMassKilograms + afterBalance.basaltMassKilograms + afterBalance.felsicMassKilograms;
    const double silicateDrift = std::abs(afterSilicate - beforeSilicate);
    const double waterDrift = std::abs(afterBalance.waterMassKilograms - beforeBalance.waterMassKilograms);
    const double massDriftKilograms = std::abs(afterBalance.totalMassKilograms - beforeBalance.totalMassKilograms);
    const double massScaleKilograms = std::max(beforeBalance.totalMassKilograms, 1.0);
    if (coreDrift > massConservationRelativeTolerance * std::max(beforeBalance.coreMassKilograms, 1.0) ||
        silicateDrift > massConservationRelativeTolerance * std::max(beforeSilicate, 1.0) ||
        waterDrift > massConservationRelativeTolerance * std::max(beforeBalance.waterMassKilograms, 1.0) ||
        massDriftKilograms > massConservationRelativeTolerance * massScaleKilograms) {
        return std::unexpected(std::format(
            "Constituent mass conservation violated: core={:.3e} silicate={:.3e} water={:.3e} total={:.3e} kg",
            coreDrift, silicateDrift, waterDrift, massDriftKilograms));
    }

    const double internalEnergyChange =
        afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules;
    const double radiogenicInput =
        afterBalance.cumulativeRadiogenicHeatJoules - beforeBalance.cumulativeRadiogenicHeatJoules;
    const double solarInput =
        afterBalance.cumulativeSolarInputEnergyJoules - beforeBalance.cumulativeSolarInputEnergyJoules;
    const double radiatedOutput =
        afterBalance.cumulativeRadiatedEnergyJoules - beforeBalance.cumulativeRadiatedEnergyJoules;
    if (radiogenicInput < -1.0 || solarInput < -1.0 || radiatedOutput < -1.0) {
        return std::unexpected("Cumulative planetary energy ledger decreased across a step");
    }

    const double expectedInternalEnergyChange = radiogenicInput + solarInput - radiatedOutput;
    const double energyResidualJoules = std::abs(internalEnergyChange - expectedInternalEnergyChange);
    const double energyScaleJoules =
        std::max({std::abs(beforeBalance.totalInternalEnergyJoules), std::abs(afterBalance.totalInternalEnergyJoules),
                  std::abs(radiogenicInput) + std::abs(solarInput) + std::abs(radiatedOutput), 1.0});
    if (energyResidualJoules > energyConservationRelativeTolerance * energyScaleJoules) {
        return std::unexpected(std::format("Energy conservation violated: residual {:.6e} J (scale {:.6e} J)",
                                           energyResidualJoules, energyScaleJoules));
    }
    if (outAfterBalance != nullptr) {
        *outAfterBalance = afterBalance;
    }
    return {};
}

} // namespace derivean::simulation::planetColumns
