// Cohesive PlanetColumns conservation ledger and full state validator (1,337 lines): computes exact deterministic
// chunked-compensated mass, enthalpy, and topography totals and enforces per-constituent mass/energy/bolide-partition
// closure, (E <-> T, phi) thermodynamic consistency, ImpactCraterCatalog structural integrity, and finiteness
// invariants with bitwise 1T == NT parity.
#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::planetColumns {
namespace {

struct ChunkBalanceTotals {
    double mantleMass = 0.0;
    double basaltMass = 0.0;
    double felsicMass = 0.0;
    double surfaceIronMass = 0.0;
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
    std::size_t firstFailedColumn = std::numeric_limits<std::size_t>::max();
};

[[nodiscard]] bool isFiniteVector3(const core::Vector3Double& vector) noexcept {
    return std::isfinite(vector.coordinateX) && std::isfinite(vector.coordinateY) && std::isfinite(vector.coordinateZ);
}

[[nodiscard]] bool isValidImpactHistoryTrack(const crustalImpacts::CellImpactHistoryTrack& track) noexcept {
    if (track.knotCount > crustalImpacts::maximumCellImpactHistoryKnotCount) {
        return false;
    }
    for (std::uint8_t knot = 0U; knot < track.knotCount; ++knot) {
        const auto& entry = track.knots[knot];
        if (!std::isfinite(entry.fluencePerSquareKilometer) || entry.fluencePerSquareKilometer < 0.0F ||
            !std::isfinite(entry.cumulativeBurialDepthMeters) || entry.cumulativeBurialDepthMeters < 0.0F ||
            !std::isfinite(entry.cumulativeDegradationOpticalDepth) || entry.cumulativeDegradationOpticalDepth < 0.0F) {
            return false;
        }
        if (knot > 0U) {
            const auto& prior = track.knots[knot - 1U];
            if (entry.fluencePerSquareKilometer < prior.fluencePerSquareKilometer ||
                entry.cumulativeBurialDepthMeters < prior.cumulativeBurialDepthMeters ||
                entry.cumulativeDegradationOpticalDepth < prior.cumulativeDegradationOpticalDepth) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] bool isValidColumnAtIndex(const PlanetColumns& columns, std::size_t index) noexcept {
    const auto& catalog = columns.impactCraters;
    if (!isValidImpactHistoryTrack(catalog.cellImpactHistoryTracks[index])) {
        return false;
    }
    if (!catalog.cellMesoscaleBandFluencePerSquareKilometer.empty()) {
        const float referenceFluence = catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[index];
        if (!std::isfinite(referenceFluence) || referenceFluence < 0.0F) {
            return false;
        }
        const auto& bandFluences = catalog.cellMesoscaleBandFluencePerSquareKilometer[index];
        const auto& bandTracks = catalog.cellMesoscaleBandHistoryTracks[index];
        for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
            if (!std::isfinite(bandFluences[bandIndex]) || bandFluences[bandIndex] < 0.0F ||
                !isValidImpactHistoryTrack(bandTracks[bandIndex])) {
                return false;
            }
        }
    }
    const float burialFluenceFloor = catalog.cellImpactBurialFluenceFloor[index];
    const float burialFluenceCeiling = catalog.cellImpactBurialFluenceCeiling[index];
    if (!std::isfinite(burialFluenceFloor) || burialFluenceFloor < 0.0F || !std::isfinite(burialFluenceCeiling) ||
        burialFluenceCeiling < 0.0F || burialFluenceFloor > burialFluenceCeiling) {
        return false;
    }
    const double originX = static_cast<double>(catalog.cellMaterialOriginX[index]);
    const double originY = static_cast<double>(catalog.cellMaterialOriginY[index]);
    const double originZ = static_cast<double>(catalog.cellMaterialOriginZ[index]);
    const double materialOriginLengthSquared = originX * originX + originY * originY + originZ * originZ;
    if (!std::isfinite(originX) || !std::isfinite(originY) || !std::isfinite(originZ) ||
        !(materialOriginLengthSquared >= 0.98 && materialOriginLengthSquared <= 1.02)) {
        return false;
    }
    const bool fieldsValid =
        std::isfinite(columns.mantleMassKilograms[index]) && (columns.mantleMassKilograms[index] > 0.0) &&
        std::isfinite(columns.basaltMassKilograms[index]) && columns.basaltMassKilograms[index] >= 0.0 &&
        std::isfinite(columns.felsicMassKilograms[index]) && columns.felsicMassKilograms[index] >= 0.0 &&
        std::isfinite(columns.surfaceIronMassKilograms[index]) && columns.surfaceIronMassKilograms[index] >= 0.0 &&
        std::isfinite(columns.waterMassKilograms[index]) && columns.waterMassKilograms[index] >= 0.0 &&
        std::isfinite(columns.mantleTemperatureKelvin[index]) && (columns.mantleTemperatureKelvin[index] > 0.0) &&
        std::isfinite(columns.crustTemperatureKelvin[index]) && (columns.crustTemperatureKelvin[index] > 0.0) &&
        std::isfinite(columns.surfaceTemperatureKelvin[index]) && (columns.surfaceTemperatureKelvin[index] > 0.0) &&
        std::isfinite(columns.mantleInternalEnergyJoules[index]) && columns.mantleInternalEnergyJoules[index] >= 0.0 &&
        std::isfinite(columns.crustInternalEnergyJoules[index]) && columns.crustInternalEnergyJoules[index] >= 0.0 &&
        std::isfinite(columns.surfaceHeatFluxWattsPerSquareMeter[index]) &&
        std::isfinite(columns.basalHeatFluxWattsPerSquareMeter[index]) &&
        std::isfinite(columns.lithosphereThicknessMeters[index]) && (columns.lithosphereThicknessMeters[index] > 0.0) &&
        std::isfinite(columns.solidificationTimeSeconds[index]) &&
        std::isfinite(columns.basaltThicknessMeters[index]) && columns.basaltThicknessMeters[index] >= 0.0 &&
        std::isfinite(columns.felsicThicknessMeters[index]) && columns.felsicThicknessMeters[index] >= 0.0 &&
        std::isfinite(columns.elevationMeters[index]) && std::isfinite(columns.cratonicKeelThicknessMeters[index]) &&
        columns.cratonicKeelThicknessMeters[index] >= 0.0 && std::isfinite(columns.crustAgeSeconds[index]) &&
        columns.crustAgeSeconds[index] >= 0.0 &&
        std::isfinite(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[index]) &&
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[index] >= 0.0 &&
        std::isfinite(columns.flexuralDeflectionMeters[index]) && std::isfinite(columns.brittleDamage[index]) &&
        columns.brittleDamage[index] >= 0.0 && columns.brittleDamage[index] <= maximumBrittleDamageValue &&
        std::isfinite(columns.lithosphereFabric[index]) && columns.lithosphereFabric[index] >= -1.0 &&
        columns.lithosphereFabric[index] <= 1.0 && std::isfinite(columns.tectonicStressPascals[index]) &&
        columns.tectonicStressPascals[index] >= 0.0 && std::isfinite(columns.strainRatePerSecond[index]) &&
        columns.strainRatePerSecond[index] >= 0.0 &&
        std::isfinite(columns.slabPullLoadKilogramsPerSquareMeter[index]) &&
        columns.slabPullLoadKilogramsPerSquareMeter[index] >= 0.0 &&
        std::isfinite(columns.slabPullForceNewtonsPerMeter[index]) &&
        columns.slabPullForceNewtonsPerMeter[index] >= 0.0 && std::isfinite(columns.slabPullDirectionEast[index]) &&
        std::isfinite(columns.slabPullDirectionNorth[index]) &&
        std::isfinite(columns.basalTractionEastPascals[index]) &&
        std::isfinite(columns.basalTractionNorthPascals[index]) &&
        std::isfinite(columns.plateVelocityEastMetersPerSecond[index]) &&
        std::isfinite(columns.plateVelocityNorthMetersPerSecond[index]) &&
        std::isfinite(columns.mantleBuoyancyPotentialKelvin[index]) &&
        std::isfinite(columns.mantleVelocityEastMetersPerSecond[index]) &&
        std::isfinite(columns.mantleVelocityNorthMetersPerSecond[index]) &&
        std::isfinite(columns.surfaceLiquidFraction[index]) && columns.surfaceLiquidFraction[index] >= 0.0 &&
        columns.surfaceLiquidFraction[index] <= 1.0 &&
        std::isfinite(catalog.cellImpactFluencePerSquareKilometer[index]) &&
        catalog.cellImpactFluencePerSquareKilometer[index] >= 0.0F &&
        std::isfinite(catalog.cellImpactBurialDepthMeters[index]) &&
        catalog.cellImpactBurialDepthMeters[index] >= 0.0F && std::isfinite(catalog.cellImpactDegradation[index]) &&
        catalog.cellImpactDegradation[index] >= 0.0F && catalog.cellImpactDegradation[index] <= 1.0F &&
        std::isfinite(catalog.cellBakedImpactReliefMeters[index]);
    if (!fieldsValid) {
        return false;
    }

    // Enforce invertible enthalpy-temperature-melt thermodynamic consistency (E <-> T, phi) on both mantle and crust.
    constexpr double thermodynamicRelativeTolerance = 1.0e-4;
    constexpr double thermodynamicAbsoluteTemperatureToleranceKelvin = 1.0e-6;
    constexpr double liquidFractionConsistencyTolerance = 1.0e-4;

    const auto expectedMantleThermalState =
        invertMantleSpecificEnthalpy(columns.mantleInternalEnergyJoules[index] / columns.mantleMassKilograms[index]);
    if (std::abs(columns.mantleTemperatureKelvin[index] - expectedMantleThermalState.temperatureKelvin) >
        thermodynamicRelativeTolerance * std::max(expectedMantleThermalState.temperatureKelvin, 1.0) +
            thermodynamicAbsoluteTemperatureToleranceKelvin) {
        return false;
    }

    const double totalCrustMassKilograms = columns.basaltMassKilograms[index] + columns.felsicMassKilograms[index] +
                                           columns.surfaceIronMassKilograms[index];
    if (totalCrustMassKilograms > 0.0) {
        const double felsicMassFraction =
            std::clamp(columns.felsicMassKilograms[index] / totalCrustMassKilograms, 0.0, 1.0);
        const double ironMassFraction =
            std::clamp(columns.surfaceIronMassKilograms[index] / totalCrustMassKilograms, 0.0, 1.0);
        const auto expectedCrustThermalState = invertCrustSpecificEnthalpy(
            columns.crustInternalEnergyJoules[index] / totalCrustMassKilograms, felsicMassFraction, ironMassFraction);
        if (std::abs(columns.crustTemperatureKelvin[index] - expectedCrustThermalState.temperatureKelvin) >
                thermodynamicRelativeTolerance * std::max(expectedCrustThermalState.temperatureKelvin, 1.0) +
                    thermodynamicAbsoluteTemperatureToleranceKelvin ||
            std::abs(columns.surfaceLiquidFraction[index] - expectedCrustThermalState.liquidFraction) >
                liquidFractionConsistencyTolerance) {
            return false;
        }
    } else if (columns.crustInternalEnergyJoules[index] > 0.0) {
        return false;
    }
    return true;
}

[[nodiscard]] std::expected<void, std::string> validateImpactCraterCatalogState(
    const crustalImpacts::ImpactCraterCatalog& catalog, std::size_t cellCount, core::WorkQueue* workQueue) {
    if (!std::isfinite(catalog.elapsedBombardmentSeconds) || catalog.elapsedBombardmentSeconds < 0.0 ||
        catalog.elapsedBombardmentWholeSeconds < 0 || !std::isfinite(catalog.elapsedBombardmentFractionalSeconds) ||
        catalog.elapsedBombardmentFractionalSeconds < 0.0 || catalog.elapsedBombardmentFractionalSeconds >= 1.0 ||
        !std::isfinite(catalog.referenceGravityMetersPerSecondSquared) ||
        !(catalog.referenceGravityMetersPerSecondSquared > 0.0) ||
        !std::isfinite(catalog.cumulativeImpactorAccretedMassKilograms) ||
        catalog.cumulativeImpactorAccretedMassKilograms < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactorDeliveredKineticEnergyJoules) ||
        catalog.cumulativeImpactorDeliveredKineticEnergyJoules < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactMeltVolumeCubicMeters) ||
        catalog.cumulativeImpactMeltVolumeCubicMeters < 0.0) {
        return std::unexpected("PlanetColumns ImpactCraterCatalog scalar header fields are invalid");
    }
    if (catalog.cellImpactFluencePerSquareKilometer.size() != cellCount ||
        catalog.cellImpactBurialDepthMeters.size() != cellCount ||
        catalog.cellImpactBurialFluenceFloor.size() != cellCount ||
        catalog.cellImpactBurialFluenceCeiling.size() != cellCount ||
        catalog.cellImpactDegradation.size() != cellCount || catalog.cellImpactHistoryTracks.size() != cellCount ||
        catalog.cellBakedImpactReliefMeters.size() != cellCount ||
        catalog.cellSurfaceGenerationId.size() != cellCount || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return std::unexpected("PlanetColumns ImpactCraterCatalog per-cell array sizes do not match carrier grid");
    }
    const bool allMesoscaleBandArraysEmpty = catalog.cellMesoscaleBandFluencePerSquareKilometer.empty() &&
                                             catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.empty() &&
                                             catalog.cellMesoscaleBandHistoryTracks.empty();
    const bool allMesoscaleBandArraysMatched =
        catalog.cellMesoscaleBandFluencePerSquareKilometer.size() == cellCount &&
        catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() == cellCount &&
        catalog.cellMesoscaleBandHistoryTracks.size() == cellCount;
    if (!allMesoscaleBandArraysEmpty && !allMesoscaleBandArraysMatched) {
        return std::unexpected(
            "PlanetColumns ImpactCraterCatalog per-band mesoscale arrays must be all empty or match carrier grid");
    }
    const std::size_t craterCount = catalog.macroCraters.size();
    const auto isValidCrater = [&](std::size_t index) noexcept -> bool {
        const auto& crater = catalog.macroCraters[index];
        const double directionLengthSquared =
            static_cast<double>(crater.centerDirectionX) * static_cast<double>(crater.centerDirectionX) +
            static_cast<double>(crater.centerDirectionY) * static_cast<double>(crater.centerDirectionY) +
            static_cast<double>(crater.centerDirectionZ) * static_cast<double>(crater.centerDirectionZ);
        return crater.hostCellIndex < cellCount && std::isfinite(crater.centerDirectionX) &&
               std::isfinite(crater.centerDirectionY) && std::isfinite(crater.centerDirectionZ) &&
               (directionLengthSquared >= 0.98 && directionLengthSquared <= 1.02) &&
               std::isfinite(crater.rimRadiusMeters) && (crater.rimRadiusMeters > 0.0F) &&
               std::isfinite(crater.excavationDepthMeters) && crater.excavationDepthMeters >= 0.0F &&
               std::isfinite(crater.rimHeightMeters) && crater.rimHeightMeters >= 0.0F &&
               std::isfinite(crater.centralUpliftHeightMeters) && crater.centralUpliftHeightMeters >= 0.0F &&
               std::isfinite(crater.burialFillMeters) && crater.burialFillMeters >= 0.0F &&
               std::isfinite(crater.degradationFraction) && crater.degradationFraction >= 0.0F &&
               crater.degradationFraction <= 1.0F && std::isfinite(crater.complexityBlend) &&
               crater.complexityBlend >= 0.0F && crater.complexityBlend <= 1.0F &&
               std::isfinite(crater.impactAngleRadians) && (crater.impactAngleRadians > 0.0F) &&
               crater.impactAngleRadians <= static_cast<float>(0.5 * std::numbers::pi) + 1.0e-5F &&
               std::isfinite(crater.impactAzimuthRadians);
    };
    if (workQueue != nullptr && craterCount >= 1024U) {
        constexpr std::size_t craterChunkSize = 512U;
        const std::size_t chunkCount = computeDeterministicChunkCount(craterCount, craterChunkSize);
        std::array<std::size_t, deterministicStackChunkCapacity> stackFailed{};
        std::vector<std::size_t> heapFailed;
        std::size_t* chunkFailed = stackFailed.data();
        if (chunkCount > deterministicStackChunkCapacity) {
            heapFailed.assign(chunkCount, craterCount);
            chunkFailed = heapFailed.data();
        } else {
            std::fill_n(chunkFailed, chunkCount, craterCount);
        }
        dispatchDeterministicChunks(craterCount, craterChunkSize, workQueue,
                                    [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                        for (std::size_t index = beginIndex; index < endIndex; ++index) {
                                            if (!isValidCrater(index)) {
                                                chunkFailed[chunkIndex] = index;
                                                return;
                                            }
                                        }
                                    });
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            if (chunkFailed[chunkIndex] < craterCount) {
                return std::unexpected(
                    std::format("PlanetColumns ImpactCraterCatalog invalid macro crater {}", chunkFailed[chunkIndex]));
            }
        }
    } else {
        for (std::size_t index = 0U; index < craterCount; ++index) {
            if (!isValidCrater(index)) {
                return std::unexpected(std::format("PlanetColumns ImpactCraterCatalog invalid macro crater {}", index));
            }
        }
    }
    return {};
}

struct CompensatedBalanceAccumulator {
    world::CompensatedSum mantleMass{};
    world::CompensatedSum basaltMass{};
    world::CompensatedSum felsicMass{};
    world::CompensatedSum surfaceIronMass{};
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

    void accumulateChunk(const ChunkBalanceTotals& chunk) noexcept {
        world::accumulate(mantleMass, chunk.mantleMass);
        world::accumulate(basaltMass, chunk.basaltMass);
        world::accumulate(felsicMass, chunk.felsicMass);
        world::accumulate(surfaceIronMass, chunk.surfaceIronMass);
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

    [[nodiscard]] ChunkBalanceTotals toChunkTotals(std::size_t firstFailedColumnValue) const noexcept {
        return ChunkBalanceTotals{
            .mantleMass = world::combined(mantleMass),
            .basaltMass = world::combined(basaltMass),
            .felsicMass = world::combined(felsicMass),
            .surfaceIronMass = world::combined(surfaceIronMass),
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
            .firstFailedColumn = firstFailedColumnValue,
        };
    }
};

template <bool ValidateColumns>
void accumulatePlanetColumnBalanceChunks(const PlanetColumns& columns, std::size_t count, std::size_t chunkSize,
                                         ChunkBalanceTotals* chunkTotals, core::WorkQueue* workQueue) {
    const auto& solidAngles = columns.grid->cellSolidAnglesSteradians;
    dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            CompensatedBalanceAccumulator accumulator{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if constexpr (ValidateColumns) {
                    if (!isValidColumnAtIndex(columns, index)) {
                        chunkTotals[chunkIndex].firstFailedColumn = index;
                        return;
                    }
                }
                world::accumulate(accumulator.mantleMass, columns.mantleMassKilograms[index]);
                world::accumulate(accumulator.basaltMass, columns.basaltMassKilograms[index]);
                world::accumulate(accumulator.felsicMass, columns.felsicMassKilograms[index]);
                world::accumulate(accumulator.surfaceIronMass, columns.surfaceIronMassKilograms[index]);
                world::accumulate(accumulator.waterMass, columns.waterMassKilograms[index]);
                world::accumulate(accumulator.mantleEnergy, columns.mantleInternalEnergyJoules[index]);
                world::accumulate(accumulator.crustEnergy, columns.crustInternalEnergyJoules[index]);

                const double solidAngle = solidAngles[index];
                const double surfaceTemperature = columns.surfaceTemperatureKelvin[index];
                const double mantleTemperature = columns.mantleTemperatureKelvin[index];
                const double elevation = columns.elevationMeters[index];
                world::accumulate(accumulator.weightedSurfaceTemperature, solidAngle * surfaceTemperature);
                world::accumulate(accumulator.weightedMantleTemperature, solidAngle * mantleTemperature);
                world::accumulate(accumulator.solidAngleSum, solidAngle);

                accumulator.minimumSurfaceTemperature =
                    std::min(accumulator.minimumSurfaceTemperature, surfaceTemperature);
                accumulator.maximumSurfaceTemperature =
                    std::max(accumulator.maximumSurfaceTemperature, surfaceTemperature);
                accumulator.minimumElevation = std::min(accumulator.minimumElevation, elevation);
                accumulator.maximumElevation = std::max(accumulator.maximumElevation, elevation);
            }
            chunkTotals[chunkIndex] = accumulator.toChunkTotals(count);
        });
}

[[nodiscard]] PlanetColumnBalance finalizePlanetColumnBalanceFromChunks(const PlanetColumns& columns,
                                                                        const ChunkBalanceTotals* chunkTotals,
                                                                        std::size_t chunkCount) noexcept {
    PlanetColumnBalance balance{};
    balance.coreMassKilograms = columns.core.massKilograms;
    balance.coreInternalEnergyJoules = columns.core.internalEnergyJoules;
    balance.cumulativeRadiatedEnergyJoules = columns.cumulativeRadiatedEnergyJoules;
    balance.cumulativeRadiatedEnergyCompensationJoules = columns.cumulativeRadiatedEnergyCompensationJoules;
    balance.cumulativeSolarInputEnergyJoules = columns.cumulativeSolarInputEnergyJoules;
    balance.cumulativeSolarInputEnergyCompensationJoules = columns.cumulativeSolarInputEnergyCompensationJoules;
    balance.cumulativeRadiogenicHeatJoules = columns.cumulativeRadiogenicHeatJoules;
    balance.cumulativeRadiogenicHeatCompensationJoules = columns.cumulativeRadiogenicHeatCompensationJoules;
    balance.bolideLedger = columns.bolideLedger;

    CompensatedBalanceAccumulator totals{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        totals.accumulateChunk(chunkTotals[chunkIndex]);
    }

    balance.mantleMassKilograms = world::combined(totals.mantleMass);
    balance.basaltMassKilograms = world::combined(totals.basaltMass);
    balance.felsicMassKilograms = world::combined(totals.felsicMass);
    balance.surfaceIronMassKilograms = world::combined(totals.surfaceIronMass);
    balance.waterMassKilograms = world::combined(totals.waterMass);

    const auto& atmosphere = columns.atmosphere;
    balance.atmosphereGasMassKilograms = atmosphere.totalAtmosphericGasMassKilograms();
    balance.atmosphericSilicateVaporMassKilograms = atmosphere.atmosphericSilicateVaporMassKilograms;
    balance.mantleVolatileMassKilograms = atmosphere.mantleWaterMassKilograms +
                                          atmosphere.mantleCarbonDioxideMassKilograms +
                                          atmosphere.mantleNitrogenMassKilograms;
    balance.crustCarbonateMassKilograms = atmosphere.crustCarbonateCarbonDioxideMassKilograms;
    balance.condensedSurfaceWaterMassKilograms = atmosphere.condensedSurfaceWaterMassKilograms;
    balance.totalConservedWaterMassKilograms = balance.waterMassKilograms + atmosphere.mantleWaterMassKilograms +
                                               atmosphere.condensedSurfaceWaterMassKilograms +
                                               atmosphere.atmosphericWaterVaporMassKilograms;
    balance.totalConservedCarbonDioxideMassKilograms = atmosphere.mantleCarbonDioxideMassKilograms +
                                                       atmosphere.crustCarbonateCarbonDioxideMassKilograms +
                                                       atmosphere.atmosphericCarbonDioxideMassKilograms;
    balance.totalConservedNitrogenMassKilograms =
        atmosphere.mantleNitrogenMassKilograms + atmosphere.atmosphericNitrogenMassKilograms;
    balance.cumulativeEscapedWaterMassKilograms = atmosphere.cumulativeEscapedWaterMassKilograms;
    balance.cumulativeEscapedCarbonDioxideMassKilograms = atmosphere.cumulativeEscapedCarbonDioxideMassKilograms;
    balance.cumulativeEscapedNitrogenMassKilograms = atmosphere.cumulativeEscapedNitrogenMassKilograms;
    balance.cumulativeEscapedSilicateVaporMassKilograms = atmosphere.cumulativeEscapedSilicateVaporMassKilograms;
    balance.cumulativeBolideDeliveredWaterMassKilograms = atmosphere.cumulativeBolideDeliveredWaterMassKilograms;
    balance.cumulativeBolideDeliveredCarbonDioxideMassKilograms =
        atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms;
    balance.cumulativeBolideDeliveredNitrogenMassKilograms = atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms;
    balance.volatileAndAtmosphereInternalEnergyJoules = atmosphere.volatileAndAtmosphereInternalEnergyJoules;
    balance.cumulativeEscapedAtmosphericEnergyJoules = atmosphere.cumulativeEscapedAtmosphericEnergyJoules;
    balance.surfaceAtmosphericPressurePascals = atmosphere.surfacePressurePascals;

    world::CompensatedSum totalMass{};
    world::accumulate(totalMass, balance.coreMassKilograms);
    world::accumulate(totalMass, balance.surfaceIronMassKilograms);
    world::accumulate(totalMass, balance.mantleMassKilograms);
    world::accumulate(totalMass, balance.basaltMassKilograms);
    world::accumulate(totalMass, balance.felsicMassKilograms);
    world::accumulate(totalMass, balance.waterMassKilograms);
    world::accumulate(totalMass, balance.atmosphereGasMassKilograms);
    world::accumulate(totalMass, balance.mantleVolatileMassKilograms);
    world::accumulate(totalMass, balance.crustCarbonateMassKilograms);
    world::accumulate(totalMass, balance.condensedSurfaceWaterMassKilograms);
    balance.totalMassKilograms = world::combined(totalMass);

    balance.mantleInternalEnergyJoules = world::combined(totals.mantleEnergy);
    balance.crustInternalEnergyJoules = world::combined(totals.crustEnergy);

    world::CompensatedSum totalEnergy{};
    world::accumulate(totalEnergy, balance.coreInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.mantleInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.crustInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.volatileAndAtmosphereInternalEnergyJoules);
    balance.totalInternalEnergyJoules = world::combined(totalEnergy);

    const double totalSolidAngle = world::combined(totals.solidAngleSum);
    balance.minimumSurfaceTemperatureKelvin = totals.minimumSurfaceTemperature;
    balance.maximumSurfaceTemperatureKelvin = totals.maximumSurfaceTemperature;
    balance.meanSurfaceTemperatureKelvin =
        totalSolidAngle > 0.0 ? (world::combined(totals.weightedSurfaceTemperature) / totalSolidAngle) : 0.0;
    balance.meanMantleTemperatureKelvin =
        totalSolidAngle > 0.0 ? (world::combined(totals.weightedMantleTemperature) / totalSolidAngle) : 0.0;
    balance.minimumElevationMeters = totals.minimumElevation;
    balance.maximumElevationMeters = totals.maximumElevation;
    return balance;
}

[[nodiscard]] std::expected<void, std::string> validatePlanetColumnsScalarsAndAtmosphere(const PlanetColumns& columns,
                                                                                         core::WorkQueue* workQueue) {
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
        !hasColumnCount(columns.felsicMassKilograms) || !hasColumnCount(columns.surfaceIronMassKilograms) ||
        !hasColumnCount(columns.cratonicKeelThicknessMeters) || !hasColumnCount(columns.crustTemperatureKelvin) ||
        !hasColumnCount(columns.crustInternalEnergyJoules) || !hasColumnCount(columns.crustAgeSeconds) ||
        !hasColumnCount(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter) ||
        !hasColumnCount(columns.waterMassKilograms) || !hasColumnCount(columns.basaltThicknessMeters) ||
        !hasColumnCount(columns.felsicThicknessMeters) || !hasColumnCount(columns.flexuralDeflectionMeters) ||
        !hasColumnCount(columns.elevationMeters) || !hasColumnCount(columns.mantleBuoyancyPotentialKelvin) ||
        !hasColumnCount(columns.mantleVelocityEastMetersPerSecond) ||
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
    if (!std::isfinite(columns.parameters.referenceRadiusMeters) || !(columns.parameters.referenceRadiusMeters > 0.0) ||
        !std::isfinite(columns.parameters.surfaceGravityMetersPerSecondSquared) ||
        !(columns.parameters.surfaceGravityMetersPerSecondSquared > 0.0) ||
        !std::isfinite(columns.parameters.totalMassKilograms) || !(columns.parameters.totalMassKilograms > 0.0) ||
        !std::isfinite(columns.parameters.presentSolarConstantWattsPerSquareMeter) ||
        columns.parameters.presentSolarConstantWattsPerSquareMeter < 0.0) {
        return std::unexpected("PlanetColumns scalar planet parameters are invalid");
    }
    const auto isValidNonNegativeCompensatedScalar = [](double value, double compensation, double total) noexcept {
        return std::isfinite(value) && value >= 0.0 && std::isfinite(compensation) && std::isfinite(total) &&
               total >= 0.0;
    };
    const auto& bolideLedger = columns.bolideLedger;
    if (!std::isfinite(columns.core.radiusMeters) || !(columns.core.radiusMeters > 0.0) ||
        !(columns.core.radiusMeters < columns.parameters.referenceRadiusMeters) ||
        !std::isfinite(columns.core.massKilograms) || !(columns.core.massKilograms > 0.0) ||
        !std::isfinite(columns.core.specificHeatCapacityJoulesPerKilogramKelvin) ||
        !(columns.core.specificHeatCapacityJoulesPerKilogramKelvin > 0.0) ||
        !std::isfinite(columns.core.temperatureKelvin) || !(columns.core.temperatureKelvin > 0.0) ||
        !std::isfinite(columns.core.internalEnergyJoules) || !(columns.core.internalEnergyJoules >= 0.0) ||
        !std::isfinite(columns.cumulativeRadiatedEnergyJoules) ||
        !std::isfinite(columns.cumulativeRadiatedEnergyCompensationJoules) ||
        !std::isfinite(columns.cumulativeSolarInputEnergyJoules) ||
        !std::isfinite(columns.cumulativeSolarInputEnergyCompensationJoules) ||
        !std::isfinite(columns.cumulativeRadiogenicHeatJoules) ||
        !std::isfinite(columns.cumulativeRadiogenicHeatCompensationJoules) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.incomingMassKilograms,
                                             bolideLedger.incomingMassCompensationKilograms,
                                             bolideLedger.totalIncomingMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.coreAccretedMassKilograms,
                                             bolideLedger.coreAccretedMassCompensationKilograms,
                                             bolideLedger.totalCoreAccretedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.ironAccretedMassKilograms,
                                             bolideLedger.ironAccretedMassCompensationKilograms,
                                             bolideLedger.totalIronAccretedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.silicateAccretedMassKilograms,
                                             bolideLedger.silicateAccretedMassCompensationKilograms,
                                             bolideLedger.totalSilicateAccretedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.volatileAccretedMassKilograms,
                                             bolideLedger.volatileAccretedMassCompensationKilograms,
                                             bolideLedger.totalVolatileAccretedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.escapedMassKilograms,
                                             bolideLedger.escapedMassCompensationKilograms,
                                             bolideLedger.totalEscapedMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.atmosphericEscapeMassKilograms,
                                             bolideLedger.atmosphericEscapeMassCompensationKilograms,
                                             bolideLedger.totalAtmosphericEscapeMassKilograms()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.incomingEnthalpyJoules,
                                             bolideLedger.incomingEnthalpyCompensationJoules,
                                             bolideLedger.totalIncomingEnthalpyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.atmosphericHeatingEnergyJoules,
                                             bolideLedger.atmosphericHeatingEnergyCompensationJoules,
                                             bolideLedger.totalAtmosphericHeatingEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.shockThermalEnergyJoules,
                                             bolideLedger.shockThermalEnergyCompensationJoules,
                                             bolideLedger.totalShockThermalEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.seismicEnergyJoules,
                                             bolideLedger.seismicEnergyCompensationJoules,
                                             bolideLedger.totalSeismicEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.ejectaWorkEnergyJoules,
                                             bolideLedger.ejectaWorkEnergyCompensationJoules,
                                             bolideLedger.totalEjectaWorkEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.escapedEnergyJoules,
                                             bolideLedger.escapedEnergyCompensationJoules,
                                             bolideLedger.totalEscapedEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.atmosphericEscapeKineticEnergyJoules,
                                             bolideLedger.atmosphericEscapeKineticEnergyCompensationJoules,
                                             bolideLedger.totalAtmosphericEscapeKineticEnergyJoules()) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.deliveredKineticEnergyJoules,
                                             bolideLedger.deliveredKineticEnergyCompensationJoules,
                                             bolideLedger.totalDeliveredKineticEnergyJoules()) ||
        !isFiniteVector3(bolideLedger.incomingLinearMomentumKilogramMetersPerSecond) ||
        !isFiniteVector3(bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond) ||
        !isFiniteVector3(bolideLedger.escapedLinearMomentumKilogramMetersPerSecond) ||
        !isValidNonNegativeCompensatedScalar(bolideLedger.escapedLinearMomentumBoundKilogramMetersPerSecond,
                                             bolideLedger.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond,
                                             bolideLedger.totalEscapedLinearMomentumBoundKilogramMetersPerSecond()) ||
        !isFiniteVector3(bolideLedger.incomingAngularMomentumKilogramMetersSquaredPerSecond) ||
        !isFiniteVector3(bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond) ||
        !isFiniteVector3(bolideLedger.escapedAngularMomentumKilogramMetersSquaredPerSecond)) {
        return std::unexpected("PlanetColumns core reservoir or external ledger is invalid");
    }
    const double coreHeatCapacity =
        columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin;
    const double expectedCoreTemperature = columns.core.internalEnergyJoules / coreHeatCapacity;
    if (!std::isfinite(expectedCoreTemperature) || std::abs(columns.core.temperatureKelvin - expectedCoreTemperature) >
                                                       1.0e-4 * std::max(expectedCoreTemperature, 1.0) + 1.0e-6) {
        return std::unexpected("PlanetColumns core reservoir temperature disagrees with internal energy");
    }
    if (auto validCatalog = validateImpactCraterCatalogState(columns.impactCraters, count, workQueue); !validCatalog) {
        return validCatalog;
    }
    const auto& atmosphere = columns.atmosphere;
    if (!std::isfinite(atmosphere.mantleWaterMassKilograms) || atmosphere.mantleWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.mantleCarbonDioxideMassKilograms) ||
        atmosphere.mantleCarbonDioxideMassKilograms < 0.0 || !std::isfinite(atmosphere.mantleNitrogenMassKilograms) ||
        atmosphere.mantleNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.crustCarbonateCarbonDioxideMassKilograms) ||
        atmosphere.crustCarbonateCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.condensedSurfaceWaterMassKilograms) ||
        atmosphere.condensedSurfaceWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericWaterVaporMassKilograms) ||
        atmosphere.atmosphericWaterVaporMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericCarbonDioxideMassKilograms) ||
        atmosphere.atmosphericCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericNitrogenMassKilograms) ||
        atmosphere.atmosphericNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericSilicateVaporMassKilograms) ||
        atmosphere.atmosphericSilicateVaporMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.volatileAndAtmosphereInternalEnergyJoules) ||
        atmosphere.volatileAndAtmosphereInternalEnergyJoules < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedWaterMassKilograms) ||
        atmosphere.cumulativeEscapedWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedCarbonDioxideMassKilograms) ||
        atmosphere.cumulativeEscapedCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedNitrogenMassKilograms) ||
        atmosphere.cumulativeEscapedNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedSilicateVaporMassKilograms) ||
        atmosphere.cumulativeEscapedSilicateVaporMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedAtmosphericEnergyJoules) ||
        atmosphere.cumulativeEscapedAtmosphericEnergyJoules < 0.0 ||
        !std::isfinite(atmosphere.cumulativeBolideDeliveredWaterMassKilograms) ||
        atmosphere.cumulativeBolideDeliveredWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms) ||
        atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms) ||
        atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.surfacePressurePascals) || atmosphere.surfacePressurePascals < 0.0 ||
        !std::isfinite(atmosphere.waterVaporPartialPressurePascals) ||
        atmosphere.waterVaporPartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.carbonDioxidePartialPressurePascals) ||
        atmosphere.carbonDioxidePartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.nitrogenPartialPressurePascals) || atmosphere.nitrogenPartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.silicateVaporPartialPressurePascals) ||
        atmosphere.silicateVaporPartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.meanMolarMassKilogramsPerMole) || !(atmosphere.meanMolarMassKilogramsPerMole > 0.0) ||
        !std::isfinite(atmosphere.scaleHeightMeters) || !(atmosphere.scaleHeightMeters > 0.0) ||
        !std::isfinite(atmosphere.infraredOpticalDepth) || atmosphere.infraredOpticalDepth < 0.0 ||
        !std::isfinite(atmosphere.greenhouseBlanketingFactor) || !(atmosphere.greenhouseBlanketingFactor >= 1.0) ||
        !std::isfinite(atmosphere.effectiveBondAlbedo) || atmosphere.effectiveBondAlbedo < 0.0 ||
        atmosphere.effectiveBondAlbedo > 1.0 || !std::isfinite(atmosphere.meridionalHeatTransportFactor) ||
        atmosphere.meridionalHeatTransportFactor < 0.0 || atmosphere.meridionalHeatTransportFactor > 1.0 ||
        !std::isfinite(atmosphere.steamSaturationFraction) || atmosphere.steamSaturationFraction < 0.0 ||
        atmosphere.steamSaturationFraction > 1.0 || !std::isfinite(atmosphere.hazeOpticalFraction) ||
        atmosphere.hazeOpticalFraction < 0.0 || atmosphere.hazeOpticalFraction > 1.0 ||
        !std::isfinite(atmosphere.silicateCondensateFraction) || atmosphere.silicateCondensateFraction < 0.0 ||
        atmosphere.silicateCondensateFraction > 1.0 || !std::isfinite(atmosphere.minimumObservedMagmaOceanFraction) ||
        atmosphere.minimumObservedMagmaOceanFraction < 0.0 || atmosphere.minimumObservedMagmaOceanFraction > 1.0 ||
        !std::isfinite(atmosphere.lastEquilibratedMantleTemperatureKelvin) ||
        atmosphere.lastEquilibratedMantleTemperatureKelvin < 0.0) {
        return std::unexpected("PlanetColumns atmospheric & volatile state is invalid");
    }

    const double totalGasMassKilograms = atmosphere.totalAtmosphericGasMassKilograms();
    if (!columns.parameters.enableAtmosphere) {
        if (totalGasMassKilograms > 0.0 || atmosphere.surfacePressurePascals > 0.0 ||
            atmosphere.waterVaporPartialPressurePascals > 0.0 || atmosphere.carbonDioxidePartialPressurePascals > 0.0 ||
            atmosphere.nitrogenPartialPressurePascals > 0.0 || atmosphere.silicateVaporPartialPressurePascals > 0.0) {
            return std::unexpected("Airless PlanetColumns carries non-zero atmospheric gas or pressure");
        }
    } else {
        const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
        const double planetRadius = std::max(columns.parameters.referenceRadiusMeters, 1.0);
        const double surfaceArea = 4.0 * std::numbers::pi * planetRadius * planetRadius;
        const double expectedSurfacePressure = totalGasMassKilograms * (gravity / surfaceArea);
        const double pressureTolerance = 1.0e-8 * std::max(expectedSurfacePressure, 1.0) + 1.0e-6;
        if (std::abs(atmosphere.surfacePressurePascals - expectedSurfacePressure) > pressureTolerance) {
            return std::unexpected("PlanetColumns surfacePressurePascals disagrees with hydrostatic gas mass");
        }
        if (!(totalGasMassKilograms > 0.0)) {
            if (atmosphere.waterVaporPartialPressurePascals > 1.0e-6 ||
                atmosphere.carbonDioxidePartialPressurePascals > 1.0e-6 ||
                atmosphere.nitrogenPartialPressurePascals > 1.0e-6 ||
                atmosphere.silicateVaporPartialPressurePascals > 1.0e-6) {
                return std::unexpected("Empty PlanetColumns atmosphere carries non-zero species partial pressure");
            }
        } else {
            const double waterMoles =
                atmosphere.atmosphericWaterVaporMassKilograms / columnAtmosphere::waterMolarMassKilogramsPerMole;
            const double carbonDioxideMoles = atmosphere.atmosphericCarbonDioxideMassKilograms /
                                              columnAtmosphere::carbonDioxideMolarMassKilogramsPerMole;
            const double nitrogenMoles =
                atmosphere.atmosphericNitrogenMassKilograms / columnAtmosphere::nitrogenMolarMassKilogramsPerMole;
            const double silicateMoles = atmosphere.atmosphericSilicateVaporMassKilograms /
                                         columnAtmosphere::silicateVaporMolarMassKilogramsPerMole;
            const double totalMoles = waterMoles + carbonDioxideMoles + nitrogenMoles + silicateMoles;
            const double expectedMeanMolarMass = totalMoles > 0.0
                                                     ? std::clamp(totalGasMassKilograms / totalMoles, 0.002, 0.10)
                                                     : columnAtmosphere::earthReferenceAirMolarMassKilogramsPerMole;
            if (std::abs(atmosphere.meanMolarMassKilogramsPerMole - expectedMeanMolarMass) >
                1.0e-8 * expectedMeanMolarMass + 1.0e-12) {
                return std::unexpected("PlanetColumns meanMolarMassKilogramsPerMole disagrees with gas mole fractions");
            }
            const double expectedWaterPressure =
                totalMoles > 0.0 ? ((waterMoles / totalMoles) * expectedSurfacePressure) : 0.0;
            const double expectedCarbonDioxidePressure =
                totalMoles > 0.0 ? ((carbonDioxideMoles / totalMoles) * expectedSurfacePressure) : 0.0;
            const double expectedNitrogenPressure =
                totalMoles > 0.0 ? ((nitrogenMoles / totalMoles) * expectedSurfacePressure) : 0.0;
            const double expectedSilicatePressure =
                totalMoles > 0.0 ? ((silicateMoles / totalMoles) * expectedSurfacePressure) : 0.0;
            if (std::abs(atmosphere.waterVaporPartialPressurePascals - expectedWaterPressure) > pressureTolerance ||
                std::abs(atmosphere.carbonDioxidePartialPressurePascals - expectedCarbonDioxidePressure) >
                    pressureTolerance ||
                std::abs(atmosphere.nitrogenPartialPressurePascals - expectedNitrogenPressure) > pressureTolerance ||
                std::abs(atmosphere.silicateVaporPartialPressurePascals - expectedSilicatePressure) >
                    pressureTolerance) {
                return std::unexpected("PlanetColumns species partial pressures disagree with Dalton mole fractions");
            }
        }
    }
    return {};
}

[[nodiscard]] std::expected<void, std::string> validatePlanetColumnsEdges(const PlanetColumns& columns,
                                                                          core::WorkQueue* workQueue) {
    const std::size_t edges = columns.grid->edges.size();
    const std::size_t edgeChunkSize = chooseDeterministicEdgeChunkSize(edges);
    const std::size_t edgeChunkCount = computeDeterministicChunkCount(edges, edgeChunkSize);
    std::array<std::size_t, deterministicStackChunkCapacity> stackFailedEdges{};
    std::vector<std::size_t> heapFailedEdges;
    std::size_t* chunkFirstFailedEdge = stackFailedEdges.data();
    if (edgeChunkCount > deterministicStackChunkCapacity) {
        heapFailedEdges.assign(edgeChunkCount, edges);
        chunkFirstFailedEdge = heapFailedEdges.data();
    } else {
        std::fill_n(chunkFirstFailedEdge, edgeChunkCount, edges);
    }
    dispatchDeterministicChunks(edges, edgeChunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                                    for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                                        if (!std::isfinite(columns.edgeFractureTimeSeconds[edgeIndex]) ||
                                            !std::isfinite(columns.edgeDamage[edgeIndex]) ||
                                            columns.edgeDamage[edgeIndex] < 0.0 ||
                                            columns.edgeDamage[edgeIndex] > maximumBrittleDamageValue) {
                                            chunkFirstFailedEdge[chunkIndex] = edgeIndex;
                                            return;
                                        }
                                    }
                                });
    for (std::size_t chunkIndex = 0U; chunkIndex < edgeChunkCount; ++chunkIndex) {
        if (chunkFirstFailedEdge[chunkIndex] < edges) {
            return std::unexpected(
                std::format("PlanetColumns validation failed at edge {}", chunkFirstFailedEdge[chunkIndex]));
        }
    }
    return {};
}

} // namespace

PlanetColumnBalance computePlanetColumnBalance(const PlanetColumns& columns, core::WorkQueue* workQueue) noexcept {
    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        PlanetColumnBalance balance{};
        balance.coreMassKilograms = columns.core.massKilograms;
        balance.coreInternalEnergyJoules = columns.core.internalEnergyJoules;
        balance.cumulativeRadiatedEnergyJoules = columns.cumulativeRadiatedEnergyJoules;
        balance.cumulativeRadiatedEnergyCompensationJoules = columns.cumulativeRadiatedEnergyCompensationJoules;
        balance.cumulativeSolarInputEnergyJoules = columns.cumulativeSolarInputEnergyJoules;
        balance.cumulativeSolarInputEnergyCompensationJoules = columns.cumulativeSolarInputEnergyCompensationJoules;
        balance.cumulativeRadiogenicHeatJoules = columns.cumulativeRadiogenicHeatJoules;
        balance.cumulativeRadiogenicHeatCompensationJoules = columns.cumulativeRadiogenicHeatCompensationJoules;
        balance.bolideLedger = columns.bolideLedger;
        balance.totalMassKilograms = balance.coreMassKilograms;
        balance.totalInternalEnergyJoules = balance.coreInternalEnergyJoules;
        return balance;
    }

    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = computeDeterministicChunkCount(count, chunkSize);
    std::array<ChunkBalanceTotals, deterministicStackChunkCapacity> stackChunks{};
    std::vector<ChunkBalanceTotals> heapChunks;
    ChunkBalanceTotals* chunkTotals = stackChunks.data();
    if (chunkCount > deterministicStackChunkCapacity) {
        heapChunks.resize(chunkCount);
        chunkTotals = heapChunks.data();
    }
    accumulatePlanetColumnBalanceChunks<false>(columns, count, chunkSize, chunkTotals, workQueue);
    return finalizePlanetColumnBalanceFromChunks(columns, chunkTotals, chunkCount);
}

world::SurfaceReference computeSurfaceReference(const PlanetColumns& columns, core::WorkQueue* workQueue) noexcept {
    world::SurfaceReference reference{};
    const double baseRadius = columns.parameters.referenceRadiusMeters;
    const std::uint32_t count = columns.columnCount();
    if (!(baseRadius > 0.0) || count == 0U || columns.elevationMeters.size() != count) {
        return reference;
    }

    struct ChunkSurfaceReference {
        double minimumRadius = std::numeric_limits<double>::infinity();
        double maximumRadius = -std::numeric_limits<double>::infinity();
        double weightedRadius = 0.0;
        double volume = 0.0;
        double solidAngle = 0.0;
    };

    const auto& solidAngles = columns.grid->cellSolidAnglesSteradians;
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = computeDeterministicChunkCount(count, chunkSize);
    std::array<ChunkSurfaceReference, deterministicStackChunkCapacity> stackChunks{};
    std::vector<ChunkSurfaceReference> heapChunks;
    ChunkSurfaceReference* chunkTotals = stackChunks.data();
    if (chunkCount > deterministicStackChunkCapacity) {
        heapChunks.resize(chunkCount);
        chunkTotals = heapChunks.data();
    }

    dispatchDeterministicChunks(count, chunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    double minimumRadius = std::numeric_limits<double>::infinity();
                                    double maximumRadius = -std::numeric_limits<double>::infinity();
                                    world::CompensatedSum weightedRadiusSum{};
                                    world::CompensatedSum volumeSum{};
                                    world::CompensatedSum solidAngleSum{};
                                    for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                                        const double radius =
                                            std::max(1.0, baseRadius + columns.elevationMeters[columnIndex]);
                                        const double solidAngle = solidAngles[columnIndex];
                                        minimumRadius = std::min(minimumRadius, radius);
                                        maximumRadius = std::max(maximumRadius, radius);
                                        world::accumulate(weightedRadiusSum, solidAngle * radius);
                                        world::accumulate(volumeSum, (solidAngle / 3.0) * radius * radius * radius);
                                        world::accumulate(solidAngleSum, solidAngle);
                                    }
                                    chunkTotals[chunkIndex] = ChunkSurfaceReference{
                                        .minimumRadius = minimumRadius,
                                        .maximumRadius = maximumRadius,
                                        .weightedRadius = world::combined(weightedRadiusSum),
                                        .volume = world::combined(volumeSum),
                                        .solidAngle = world::combined(solidAngleSum),
                                    };
                                });

    double minimumRadius = std::numeric_limits<double>::infinity();
    double maximumRadius = -std::numeric_limits<double>::infinity();
    world::CompensatedSum weightedRadiusSum{};
    world::CompensatedSum volumeSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& chunk = chunkTotals[chunkIndex];
        minimumRadius = std::min(minimumRadius, chunk.minimumRadius);
        maximumRadius = std::max(maximumRadius, chunk.maximumRadius);
        world::accumulate(weightedRadiusSum, chunk.weightedRadius);
        world::accumulate(volumeSum, chunk.volume);
        world::accumulate(solidAngleSum, chunk.solidAngle);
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

std::expected<PlanetColumnBalance, std::string> validateAndComputePlanetColumnBalance(const PlanetColumns& columns,
                                                                                      core::WorkQueue* workQueue) {
    if (auto validScalars = validatePlanetColumnsScalarsAndAtmosphere(columns, workQueue); !validScalars) {
        return std::unexpected(std::move(validScalars.error()));
    }
    const std::size_t count = columns.grid->totalCellCount;
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = computeDeterministicChunkCount(count, chunkSize);
    std::array<ChunkBalanceTotals, deterministicStackChunkCapacity> stackChunks{};
    std::vector<ChunkBalanceTotals> heapChunks;
    ChunkBalanceTotals* chunkTotals = stackChunks.data();
    if (chunkCount > deterministicStackChunkCapacity) {
        heapChunks.resize(chunkCount);
        chunkTotals = heapChunks.data();
    }
    // Fused single-pass validation + compensated balance accumulation cuts verification memory bandwidth in half.
    accumulatePlanetColumnBalanceChunks<true>(columns, count, chunkSize, chunkTotals, workQueue);
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkTotals[chunkIndex].firstFailedColumn < count) {
            return std::unexpected(
                std::format("PlanetColumns validation failed at column {}", chunkTotals[chunkIndex].firstFailedColumn));
        }
    }
    if (auto validEdges = validatePlanetColumnsEdges(columns, workQueue); !validEdges) {
        return std::unexpected(std::move(validEdges.error()));
    }
    return finalizePlanetColumnBalanceFromChunks(columns, chunkTotals, chunkCount);
}

std::expected<void, std::string> validatePlanetColumnsState(const PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (auto validScalars = validatePlanetColumnsScalarsAndAtmosphere(columns, workQueue); !validScalars) {
        return validScalars;
    }
    const std::size_t count = columns.grid->totalCellCount;
    const std::size_t columnChunkSize = chooseDeterministicColumnChunkSize(count);
    const std::size_t columnChunkCount = computeDeterministicChunkCount(count, columnChunkSize);
    std::array<std::size_t, deterministicStackChunkCapacity> stackFailedColumns{};
    std::vector<std::size_t> heapFailedColumns;
    std::size_t* chunkFirstFailedColumn = stackFailedColumns.data();
    if (columnChunkCount > deterministicStackChunkCapacity) {
        heapFailedColumns.assign(columnChunkCount, count);
        chunkFirstFailedColumn = heapFailedColumns.data();
    } else {
        std::fill_n(chunkFirstFailedColumn, columnChunkCount, count);
    }
    dispatchDeterministicChunks(count, columnChunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                                        if (!isValidColumnAtIndex(columns, index)) {
                                            chunkFirstFailedColumn[chunkIndex] = index;
                                            return;
                                        }
                                    }
                                });
    for (std::size_t chunkIndex = 0U; chunkIndex < columnChunkCount; ++chunkIndex) {
        if (chunkFirstFailedColumn[chunkIndex] < count) {
            return std::unexpected(
                std::format("PlanetColumns validation failed at column {}", chunkFirstFailedColumn[chunkIndex]));
        }
    }
    return validatePlanetColumnsEdges(columns, workQueue);
}

std::expected<void, std::string> verifyPlanetColumnStepFromBalance(const PlanetColumnBalance& beforeBalance,
                                                                   const PlanetColumns& after,
                                                                   core::WorkQueue* workQueue,
                                                                   PlanetColumnBalance* outAfterBalance) {
    auto validatedBalance = validateAndComputePlanetColumnBalance(after, workQueue);
    if (!validatedBalance) {
        return std::unexpected(std::move(validatedBalance.error()));
    }
    const auto& afterBalance = *validatedBalance;

    // Verify conserved constituent families individually (metallic iron = core + surfaceIron, core subset,
    // total silicates = mantle + basalt + felsic, water) plus total mass, accounting for external bolide accretion.
    const auto& beforeBolide = beforeBalance.bolideLedger;
    const auto& afterBolide = afterBalance.bolideLedger;
    const double incomingMassDelta = computeCompensatedScalarDelta(
        beforeBolide.incomingMassKilograms, beforeBolide.incomingMassCompensationKilograms,
        afterBolide.incomingMassKilograms, afterBolide.incomingMassCompensationKilograms);
    const double expectedCoreAccretion = computeCompensatedScalarDelta(
        beforeBolide.coreAccretedMassKilograms, beforeBolide.coreAccretedMassCompensationKilograms,
        afterBolide.coreAccretedMassKilograms, afterBolide.coreAccretedMassCompensationKilograms);
    const double expectedIronAccretion = computeCompensatedScalarDelta(
        beforeBolide.ironAccretedMassKilograms, beforeBolide.ironAccretedMassCompensationKilograms,
        afterBolide.ironAccretedMassKilograms, afterBolide.ironAccretedMassCompensationKilograms);
    const double expectedSilicateAccretion = computeCompensatedScalarDelta(
        beforeBolide.silicateAccretedMassKilograms, beforeBolide.silicateAccretedMassCompensationKilograms,
        afterBolide.silicateAccretedMassKilograms, afterBolide.silicateAccretedMassCompensationKilograms);
    const double expectedVolatileAccretion = computeCompensatedScalarDelta(
        beforeBolide.volatileAccretedMassKilograms, beforeBolide.volatileAccretedMassCompensationKilograms,
        afterBolide.volatileAccretedMassKilograms, afterBolide.volatileAccretedMassCompensationKilograms);
    const double escapedMassDelta =
        computeCompensatedScalarDelta(beforeBolide.escapedMassKilograms, beforeBolide.escapedMassCompensationKilograms,
                                      afterBolide.escapedMassKilograms, afterBolide.escapedMassCompensationKilograms);
    const double atmosphericEscapeMassDelta = computeCompensatedScalarDelta(
        beforeBolide.atmosphericEscapeMassKilograms, beforeBolide.atmosphericEscapeMassCompensationKilograms,
        afterBolide.atmosphericEscapeMassKilograms, afterBolide.atmosphericEscapeMassCompensationKilograms);
    const double escapedMomentumBoundDelta =
        computeCompensatedScalarDelta(beforeBolide.escapedLinearMomentumBoundKilogramMetersPerSecond,
                                      beforeBolide.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond,
                                      afterBolide.escapedLinearMomentumBoundKilogramMetersPerSecond,
                                      afterBolide.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond);
    if (incomingMassDelta < -1.0 || expectedCoreAccretion < -1.0 || expectedIronAccretion < -1.0 ||
        expectedSilicateAccretion < -1.0 || expectedVolatileAccretion < -1.0 || escapedMassDelta < -1.0 ||
        atmosphericEscapeMassDelta < -1.0 || escapedMomentumBoundDelta < -1.0) {
        return std::unexpected("Cumulative bolide mass or momentum-bound ledger decreased across a step");
    }

    // Verify complete incoming projectile mass closure (incoming == accretedIron + accretedSilicate + accretedVolatile
    // + escaped) both cumulatively and across this step so clearing escaped mass is immediately rejected.
    const double cumulativeIncomingBolideMass = afterBolide.totalIncomingMassKilograms();
    const double cumulativeAccountedBolideMass =
        afterBolide.totalIronAccretedMassKilograms() + afterBolide.totalSilicateAccretedMassKilograms() +
        afterBolide.totalVolatileAccretedMassKilograms() + afterBolide.totalEscapedMassKilograms();
    const double cumulativeBolideMassScale =
        std::max({cumulativeIncomingBolideMass, cumulativeAccountedBolideMass, 1.0});
    const double cumulativeBolideMassResidual = std::abs(cumulativeIncomingBolideMass - cumulativeAccountedBolideMass);
    const double stepAccountedBolideMass =
        expectedIronAccretion + expectedSilicateAccretion + expectedVolatileAccretion + escapedMassDelta;
    const double stepBolideMassResidual = std::abs(incomingMassDelta - stepAccountedBolideMass);
    const double stepBolideMassTolerance =
        massConservationRelativeTolerance * std::max({incomingMassDelta, stepAccountedBolideMass, 1.0}) +
        1.0e-13 * cumulativeBolideMassScale;
    if (cumulativeBolideMassResidual > massConservationRelativeTolerance * cumulativeBolideMassScale ||
        stepBolideMassResidual > stepBolideMassTolerance) {
        return std::unexpected(std::format(
            "Bolide projectile mass partition violated: step residual {:.6e} kg, cumulative residual {:.6e} kg",
            stepBolideMassResidual, cumulativeBolideMassResidual));
    }

    // Verify complete linear and angular momentum closure (incoming == delivered + escaped) and Cauchy-Schwarz
    // escaping ejecta impulse bound |p_escaped| <= sum(sqrt(2 * m_escaped * E_escaped)) cumulatively and per step.
    const auto cumulativeLinearClosure =
        core::subtractVectors(afterBolide.incomingLinearMomentumKilogramMetersPerSecond,
                              core::addVectors(afterBolide.deliveredLinearMomentumKilogramMetersPerSecond,
                                               afterBolide.escapedLinearMomentumKilogramMetersPerSecond));
    const double cumulativeLinearScale =
        std::max({core::computeVectorLength(afterBolide.incomingLinearMomentumKilogramMetersPerSecond),
                  core::computeVectorLength(afterBolide.deliveredLinearMomentumKilogramMetersPerSecond),
                  core::computeVectorLength(afterBolide.escapedLinearMomentumKilogramMetersPerSecond), 1.0});
    const auto stepIncomingLinear = core::subtractVectors(afterBolide.incomingLinearMomentumKilogramMetersPerSecond,
                                                          beforeBolide.incomingLinearMomentumKilogramMetersPerSecond);
    const auto stepDeliveredLinear = core::subtractVectors(afterBolide.deliveredLinearMomentumKilogramMetersPerSecond,
                                                           beforeBolide.deliveredLinearMomentumKilogramMetersPerSecond);
    const auto stepEscapedLinear = core::subtractVectors(afterBolide.escapedLinearMomentumKilogramMetersPerSecond,
                                                         beforeBolide.escapedLinearMomentumKilogramMetersPerSecond);
    const auto stepLinearClosure =
        core::subtractVectors(stepIncomingLinear, core::addVectors(stepDeliveredLinear, stepEscapedLinear));
    const double stepLinearScale =
        std::max({core::computeVectorLength(stepIncomingLinear), core::computeVectorLength(stepDeliveredLinear),
                  core::computeVectorLength(stepEscapedLinear), 1.0});
    const double cumulativeLinearResidual = core::computeVectorLength(cumulativeLinearClosure);
    const double stepLinearResidual = core::computeVectorLength(stepLinearClosure);
    const double stepLinearTolerance =
        energyConservationRelativeTolerance * stepLinearScale + 1.0e-12 * cumulativeLinearScale;
    const double stepEscapedLinearMagnitude = core::computeVectorLength(stepEscapedLinear);
    const double cumulativeEscapedLinearMagnitude =
        core::computeVectorLength(afterBolide.escapedLinearMomentumKilogramMetersPerSecond);
    const double bolideEscapedEnergy =
        computeCompensatedScalarDelta(beforeBolide.escapedEnergyJoules, beforeBolide.escapedEnergyCompensationJoules,
                                      afterBolide.escapedEnergyJoules, afterBolide.escapedEnergyCompensationJoules);
    const double bolideAtmosphericEscapeKineticEnergy = computeCompensatedScalarDelta(
        beforeBolide.atmosphericEscapeKineticEnergyJoules,
        beforeBolide.atmosphericEscapeKineticEnergyCompensationJoules, afterBolide.atmosphericEscapeKineticEnergyJoules,
        afterBolide.atmosphericEscapeKineticEnergyCompensationJoules);
    const double bolideEscapedEnergyForMomentum =
        std::max(0.0, bolideEscapedEnergy + bolideAtmosphericEscapeKineticEnergy);
    const double cumulativeTotalEscapedMassForMomentum =
        afterBolide.totalEscapedMassKilograms() + afterBolide.totalAtmosphericEscapeMassKilograms();
    const double cumulativeTotalEscapedEnergyForMomentum =
        afterBolide.totalEscapedEnergyJoules() + afterBolide.totalAtmosphericEscapeKineticEnergyJoules();
    const double independentCumulativeEscapedMomentumLimit =
        std::sqrt(std::max(0.0, 2.0 * cumulativeTotalEscapedMassForMomentum * cumulativeTotalEscapedEnergyForMomentum));
    const double independentStepEscapedMomentumLimit = std::sqrt(std::max(
        0.0, 2.0 * std::max(0.0, escapedMassDelta + atmosphericEscapeMassDelta) * bolideEscapedEnergyForMomentum));
    const double cumulativeEscapedMomentumBound = afterBolide.totalEscapedLinearMomentumBoundKilogramMetersPerSecond();
    const double effectiveCumulativeEscapedLimit =
        std::min(cumulativeEscapedMomentumBound, independentCumulativeEscapedMomentumLimit);
    const double effectiveStepEscapedLimit =
        std::min(std::max(0.0, escapedMomentumBoundDelta), independentStepEscapedMomentumLimit);
    const double cumulativeEscapedAllowance =
        independentCumulativeEscapedMomentumLimit > 0.0 ? (1.0e-12 * cumulativeLinearScale) : 0.0;
    const double beforeEscapedLinearScale =
        std::max(core::computeVectorLength(beforeBolide.escapedLinearMomentumKilogramMetersPerSecond),
                 beforeBolide.totalEscapedLinearMomentumBoundKilogramMetersPerSecond());
    const double stepEscapedAllowance =
        independentStepEscapedMomentumLimit > 0.0 ? (1.0e-12 * beforeEscapedLinearScale) : 0.0;
    if (cumulativeLinearResidual > energyConservationRelativeTolerance * cumulativeLinearScale ||
        stepLinearResidual > stepLinearTolerance ||
        cumulativeEscapedMomentumBound >
            independentCumulativeEscapedMomentumLimit * (1.0 + 1.0e-10) + cumulativeEscapedAllowance ||
        escapedMomentumBoundDelta > independentStepEscapedMomentumLimit * (1.0 + 1.0e-10) + stepEscapedAllowance ||
        cumulativeEscapedLinearMagnitude >
            effectiveCumulativeEscapedLimit * (1.0 + 1.0e-10) + cumulativeEscapedAllowance ||
        stepEscapedLinearMagnitude > effectiveStepEscapedLimit * (1.0 + 1.0e-10) + stepEscapedAllowance) {
        return std::unexpected(std::format(
            "Bolide linear momentum conservation violated: step residual {:.6e}, cumulative residual {:.6e} kg*m/s",
            stepLinearResidual, cumulativeLinearResidual));
    }

    const auto cumulativeAngularClosure =
        core::subtractVectors(afterBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                              core::addVectors(afterBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                                               afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond));
    const double cumulativeAngularScale =
        std::max({core::computeVectorLength(afterBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond),
                  core::computeVectorLength(afterBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond),
                  core::computeVectorLength(afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond), 1.0});
    const auto stepIncomingAngular =
        core::subtractVectors(afterBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                              beforeBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond);
    const auto stepDeliveredAngular =
        core::subtractVectors(afterBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                              beforeBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    const auto stepEscapedAngular =
        core::subtractVectors(afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond,
                              beforeBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    const auto stepAngularClosure =
        core::subtractVectors(stepIncomingAngular, core::addVectors(stepDeliveredAngular, stepEscapedAngular));
    const double stepAngularScale =
        std::max({core::computeVectorLength(stepIncomingAngular), core::computeVectorLength(stepDeliveredAngular),
                  core::computeVectorLength(stepEscapedAngular), 1.0});
    const double cumulativeAngularResidual = core::computeVectorLength(cumulativeAngularClosure);
    const double stepAngularResidual = core::computeVectorLength(stepAngularClosure);
    const double stepAngularTolerance =
        energyConservationRelativeTolerance * stepAngularScale + 1.0e-12 * cumulativeAngularScale;
    const double planetRadiusMeters = std::max(after.parameters.referenceRadiusMeters, 1.0);
    const double cumulativeEscapedAngularMagnitude =
        core::computeVectorLength(afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    const double stepEscapedAngularMagnitude = core::computeVectorLength(stepEscapedAngular);
    const double independentCumulativeEscapedAngularLimit =
        planetRadiusMeters * independentCumulativeEscapedMomentumLimit;
    const double independentStepEscapedAngularLimit = planetRadiusMeters * independentStepEscapedMomentumLimit;
    const double cumulativeEscapedAngularAllowance =
        independentCumulativeEscapedAngularLimit > 0.0 ? (1.0e-12 * cumulativeAngularScale) : 0.0;
    const double beforeEscapedAngularScale =
        core::computeVectorLength(beforeBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    const double stepEscapedAngularAllowance =
        independentStepEscapedAngularLimit > 0.0 ? (1.0e-12 * beforeEscapedAngularScale) : 0.0;
    if (cumulativeAngularResidual > energyConservationRelativeTolerance * cumulativeAngularScale ||
        stepAngularResidual > stepAngularTolerance ||
        cumulativeEscapedAngularMagnitude >
            independentCumulativeEscapedAngularLimit * (1.0 + 1.0e-10) + cumulativeEscapedAngularAllowance ||
        stepEscapedAngularMagnitude >
            independentStepEscapedAngularLimit * (1.0 + 1.0e-10) + stepEscapedAngularAllowance) {
        return std::unexpected(std::format(
            "Bolide angular momentum conservation violated: step residual {:.6e}, cumulative residual {:.6e} kg*m^2/s",
            stepAngularResidual, cumulativeAngularResidual));
    }

    const double escapedWaterDelta =
        afterBalance.cumulativeEscapedWaterMassKilograms - beforeBalance.cumulativeEscapedWaterMassKilograms;
    const double escapedCarbonDioxideDelta = afterBalance.cumulativeEscapedCarbonDioxideMassKilograms -
                                             beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms;
    const double escapedNitrogenDelta =
        afterBalance.cumulativeEscapedNitrogenMassKilograms - beforeBalance.cumulativeEscapedNitrogenMassKilograms;
    const double escapedSilicateVaporDelta = afterBalance.cumulativeEscapedSilicateVaporMassKilograms -
                                             beforeBalance.cumulativeEscapedSilicateVaporMassKilograms;
    const double bolideWaterDelta = afterBalance.cumulativeBolideDeliveredWaterMassKilograms -
                                    beforeBalance.cumulativeBolideDeliveredWaterMassKilograms;
    const double bolideCarbonDioxideDelta = afterBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms -
                                            beforeBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms;
    const double bolideNitrogenDelta = afterBalance.cumulativeBolideDeliveredNitrogenMassKilograms -
                                       beforeBalance.cumulativeBolideDeliveredNitrogenMassKilograms;
    if (escapedWaterDelta < -1.0 || escapedCarbonDioxideDelta < -1.0 || escapedNitrogenDelta < -1.0 ||
        escapedSilicateVaporDelta < -1.0 || bolideWaterDelta < -1.0 || bolideCarbonDioxideDelta < -1.0 ||
        bolideNitrogenDelta < -1.0) {
        return std::unexpected("Cumulative atmospheric escape or volatile delivery ledger decreased across a step");
    }
    const double cumulativeBolideVolatileSpeciesSum = afterBalance.cumulativeBolideDeliveredWaterMassKilograms +
                                                      afterBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms +
                                                      afterBalance.cumulativeBolideDeliveredNitrogenMassKilograms;
    const double cumulativeBolideVolatileAccreted = afterBolide.totalVolatileAccretedMassKilograms();
    const double cumulativeBolideVolatileScale =
        std::max({cumulativeBolideVolatileAccreted, cumulativeBolideVolatileSpeciesSum, 1.0});
    const double stepBolideVolatileSpeciesSum = bolideWaterDelta + bolideCarbonDioxideDelta + bolideNitrogenDelta;
    const double stepBolideVolatileTolerance =
        massConservationRelativeTolerance * std::max({expectedVolatileAccretion, stepBolideVolatileSpeciesSum, 1.0}) +
        1.0e-13 * cumulativeBolideVolatileScale;
    if (std::abs(cumulativeBolideVolatileSpeciesSum - cumulativeBolideVolatileAccreted) >
            massConservationRelativeTolerance * cumulativeBolideVolatileScale ||
        std::abs(stepBolideVolatileSpeciesSum - expectedVolatileAccretion) > stepBolideVolatileTolerance) {
        return std::unexpected("Bolide volatile accretion ledger does not match per-species volatile delivery sum");
    }

    const double beforeIron = beforeBalance.coreMassKilograms + beforeBalance.surfaceIronMassKilograms;
    const double afterIron = afterBalance.coreMassKilograms + afterBalance.surfaceIronMassKilograms;
    const double coreDrift =
        std::abs((afterBalance.coreMassKilograms - beforeBalance.coreMassKilograms) - expectedCoreAccretion);
    const double ironDrift = std::abs((afterIron - beforeIron) - expectedIronAccretion);
    const double beforeSilicate = beforeBalance.mantleMassKilograms + beforeBalance.basaltMassKilograms +
                                  beforeBalance.felsicMassKilograms +
                                  beforeBalance.atmosphericSilicateVaporMassKilograms;
    const double afterSilicate = afterBalance.mantleMassKilograms + afterBalance.basaltMassKilograms +
                                 afterBalance.felsicMassKilograms + afterBalance.atmosphericSilicateVaporMassKilograms;
    const double silicateDrift =
        std::abs((afterSilicate - beforeSilicate) + escapedSilicateVaporDelta - expectedSilicateAccretion);
    const double waterDrift =
        std::abs((afterBalance.totalConservedWaterMassKilograms - beforeBalance.totalConservedWaterMassKilograms) +
                 escapedWaterDelta - bolideWaterDelta);
    const double carbonDioxideDrift = std::abs((afterBalance.totalConservedCarbonDioxideMassKilograms -
                                                beforeBalance.totalConservedCarbonDioxideMassKilograms) +
                                               escapedCarbonDioxideDelta - bolideCarbonDioxideDelta);
    const double nitrogenDrift = std::abs(
        (afterBalance.totalConservedNitrogenMassKilograms - beforeBalance.totalConservedNitrogenMassKilograms) +
        escapedNitrogenDelta - bolideNitrogenDelta);
    const double totalAtmosphericEscapedMassDelta =
        escapedWaterDelta + escapedCarbonDioxideDelta + escapedNitrogenDelta + escapedSilicateVaporDelta;
    const double massDriftKilograms = std::abs(
        (afterBalance.totalMassKilograms - beforeBalance.totalMassKilograms) + totalAtmosphericEscapedMassDelta -
        (expectedIronAccretion + expectedSilicateAccretion + expectedVolatileAccretion));
    const double massScaleKilograms = std::max(beforeBalance.totalMassKilograms, 1.0);
    if (coreDrift > massConservationRelativeTolerance * std::max(beforeBalance.coreMassKilograms, 1.0) ||
        ironDrift > massConservationRelativeTolerance * std::max(beforeIron, 1.0) ||
        silicateDrift > massConservationRelativeTolerance * std::max(beforeSilicate, 1.0) ||
        waterDrift > massConservationRelativeTolerance *
                         std::max({beforeBalance.totalConservedWaterMassKilograms, bolideWaterDelta, 1.0}) ||
        carbonDioxideDrift >
            massConservationRelativeTolerance *
                std::max({beforeBalance.totalConservedCarbonDioxideMassKilograms, bolideCarbonDioxideDelta, 1.0}) ||
        nitrogenDrift > massConservationRelativeTolerance *
                            std::max({beforeBalance.totalConservedNitrogenMassKilograms, bolideNitrogenDelta, 1.0}) ||
        massDriftKilograms > massConservationRelativeTolerance * massScaleKilograms) {
        return std::unexpected(std::format(
            "Constituent mass conservation violated: core={:.3e} iron={:.3e} silicate={:.3e} water={:.3e} co2={:.3e} "
            "n2={:.3e} total={:.3e} kg",
            coreDrift, ironDrift, silicateDrift, waterDrift, carbonDioxideDrift, nitrogenDrift, massDriftKilograms));
    }

    const double radiogenicInput = computeCompensatedScalarDelta(
        beforeBalance.cumulativeRadiogenicHeatJoules, beforeBalance.cumulativeRadiogenicHeatCompensationJoules,
        afterBalance.cumulativeRadiogenicHeatJoules, afterBalance.cumulativeRadiogenicHeatCompensationJoules);
    const double solarInput = computeCompensatedScalarDelta(
        beforeBalance.cumulativeSolarInputEnergyJoules, beforeBalance.cumulativeSolarInputEnergyCompensationJoules,
        afterBalance.cumulativeSolarInputEnergyJoules, afterBalance.cumulativeSolarInputEnergyCompensationJoules);
    const double bolideIncomingEnthalpy = computeCompensatedScalarDelta(
        beforeBolide.incomingEnthalpyJoules, beforeBolide.incomingEnthalpyCompensationJoules,
        afterBolide.incomingEnthalpyJoules, afterBolide.incomingEnthalpyCompensationJoules);
    const double bolideAtmosphericHeating = computeCompensatedScalarDelta(
        beforeBolide.atmosphericHeatingEnergyJoules, beforeBolide.atmosphericHeatingEnergyCompensationJoules,
        afterBolide.atmosphericHeatingEnergyJoules, afterBolide.atmosphericHeatingEnergyCompensationJoules);
    const double bolideShockThermal = computeCompensatedScalarDelta(
        beforeBolide.shockThermalEnergyJoules, beforeBolide.shockThermalEnergyCompensationJoules,
        afterBolide.shockThermalEnergyJoules, afterBolide.shockThermalEnergyCompensationJoules);
    const double bolideSeismic =
        computeCompensatedScalarDelta(beforeBolide.seismicEnergyJoules, beforeBolide.seismicEnergyCompensationJoules,
                                      afterBolide.seismicEnergyJoules, afterBolide.seismicEnergyCompensationJoules);
    const double bolideEjectaWork = computeCompensatedScalarDelta(
        beforeBolide.ejectaWorkEnergyJoules, beforeBolide.ejectaWorkEnergyCompensationJoules,
        afterBolide.ejectaWorkEnergyJoules, afterBolide.ejectaWorkEnergyCompensationJoules);
    const double bolideDeliveredKineticEnergy = computeCompensatedScalarDelta(
        beforeBolide.deliveredKineticEnergyJoules, beforeBolide.deliveredKineticEnergyCompensationJoules,
        afterBolide.deliveredKineticEnergyJoules, afterBolide.deliveredKineticEnergyCompensationJoules);
    const double radiatedOutput = computeCompensatedScalarDelta(
        beforeBalance.cumulativeRadiatedEnergyJoules, beforeBalance.cumulativeRadiatedEnergyCompensationJoules,
        afterBalance.cumulativeRadiatedEnergyJoules, afterBalance.cumulativeRadiatedEnergyCompensationJoules);
    const double escapedAtmosphericEnergy =
        afterBalance.cumulativeEscapedAtmosphericEnergyJoules - beforeBalance.cumulativeEscapedAtmosphericEnergyJoules;
    if (radiogenicInput < -1.0 || solarInput < -1.0 || bolideIncomingEnthalpy < -1.0 ||
        bolideAtmosphericHeating < -1.0 || bolideShockThermal < -1.0 || bolideSeismic < -1.0 ||
        bolideEjectaWork < -1.0 || bolideEscapedEnergy < -1.0 || bolideAtmosphericEscapeKineticEnergy < -1.0 ||
        bolideDeliveredKineticEnergy < -1.0 || radiatedOutput < -1.0 || escapedAtmosphericEnergy < -1.0) {
        return std::unexpected("Cumulative planetary energy ledger decreased across a step");
    }

    // Reconcile impact-driven atmospheric escape mass against both constituent escape ledgers (must not exceed total
    // escaped atmospheric gas) and gravitational mechanical escape work (E_atm == m_atm * g * R_p).
    const double cumulativeEscapedGasConstituents =
        afterBalance.cumulativeEscapedWaterMassKilograms + afterBalance.cumulativeEscapedCarbonDioxideMassKilograms +
        afterBalance.cumulativeEscapedNitrogenMassKilograms + afterBalance.cumulativeEscapedSilicateVaporMassKilograms;
    const double stepEscapedGasConstituents =
        escapedWaterDelta + escapedCarbonDioxideDelta + escapedNitrogenDelta + escapedSilicateVaporDelta;
    const double cumulativeBolideAtmosphericEscapeMass = afterBolide.totalAtmosphericEscapeMassKilograms();
    if (cumulativeBolideAtmosphericEscapeMass >
            cumulativeEscapedGasConstituents * (1.0 + massConservationRelativeTolerance) + 1.0e-6 ||
        atmosphericEscapeMassDelta > stepEscapedGasConstituents * (1.0 + massConservationRelativeTolerance) +
                                         1.0e-12 * std::max(cumulativeEscapedGasConstituents, 1.0)) {
        return std::unexpected("Bolide impact atmospheric escape mass exceeds escaped gas constituent ledgers");
    }
    const double specificEscapeEnergyJoulesPerKilogram =
        std::clamp(after.parameters.surfaceGravityMetersPerSecondSquared, 0.1, 100.0) * planetRadiusMeters;
    const double cumulativeBolideAtmosphericEscapeWork = afterBolide.totalAtmosphericEscapeKineticEnergyJoules();
    const double expectedCumulativeAtmosphericEscapeWork =
        cumulativeBolideAtmosphericEscapeMass * specificEscapeEnergyJoulesPerKilogram;
    const double expectedStepAtmosphericEscapeWork = atmosphericEscapeMassDelta * specificEscapeEnergyJoulesPerKilogram;
    const double cumulativeAtmosphericEscapeWorkScale =
        std::max({cumulativeBolideAtmosphericEscapeWork, expectedCumulativeAtmosphericEscapeWork, 1.0});
    const double stepAtmosphericEscapeWorkScale =
        std::max({bolideAtmosphericEscapeKineticEnergy, expectedStepAtmosphericEscapeWork, 1.0});
    if (std::abs(cumulativeBolideAtmosphericEscapeWork - expectedCumulativeAtmosphericEscapeWork) >
            energyConservationRelativeTolerance * cumulativeAtmosphericEscapeWorkScale + 1.0 ||
        std::abs(bolideAtmosphericEscapeKineticEnergy - expectedStepAtmosphericEscapeWork) >
            energyConservationRelativeTolerance * stepAtmosphericEscapeWorkScale +
                1.0e-12 * cumulativeAtmosphericEscapeWorkScale + 1.0) {
        return std::unexpected("Bolide impact atmospheric escape mass disagrees with mechanical escape work ledger");
    }

    // Verify 100% bolide kinetic-energy partition closure on both the cumulative ledger (free of subtraction noise)
    // and the step increment (accounting for IEEE-754 ULP cancellation when step KE << cumulative Hadean KE).
    const double cumulativeDeliveredBolideKineticEnergy = afterBolide.totalDeliveredKineticEnergyJoules();
    const double cumulativePartitionedBolideKineticEnergy =
        afterBolide.totalAtmosphericHeatingEnergyJoules() + afterBolide.totalShockThermalEnergyJoules() +
        afterBolide.totalSeismicEnergyJoules() + afterBolide.totalEjectaWorkEnergyJoules() +
        afterBolide.totalEscapedEnergyJoules() + cumulativeBolideAtmosphericEscapeWork;
    const double cumulativeBolideKineticResidual =
        std::abs(cumulativeDeliveredBolideKineticEnergy - cumulativePartitionedBolideKineticEnergy);
    const double cumulativeBolideKineticScale =
        std::max({cumulativeDeliveredBolideKineticEnergy, cumulativePartitionedBolideKineticEnergy, 1.0});
    const double partitionedBolideKineticEnergy = bolideAtmosphericHeating + bolideShockThermal + bolideSeismic +
                                                  bolideEjectaWork + bolideEscapedEnergy +
                                                  bolideAtmosphericEscapeKineticEnergy;
    const double bolideKineticResidual = std::abs(bolideDeliveredKineticEnergy - partitionedBolideKineticEnergy);
    const double bolideKineticTolerance =
        energyConservationRelativeTolerance *
            std::max({bolideDeliveredKineticEnergy, partitionedBolideKineticEnergy, 1.0}) +
        1.0e-13 * cumulativeBolideKineticScale;
    if (cumulativeBolideKineticResidual > energyConservationRelativeTolerance * cumulativeBolideKineticScale ||
        bolideKineticResidual > bolideKineticTolerance) {
        return std::unexpected(std::format(
            "Bolide kinetic-energy partition violated: step residual {:.6e} J (tol {:.6e} J), cumulative residual "
            "{:.6e} J",
            bolideKineticResidual, bolideKineticTolerance, cumulativeBolideKineticResidual));
    }

    // Account for 100% of non-escaping bolide kinetic energy inside planetary internal energy:
    // atmosphericEscapeKineticEnergyJoules is deducted proportionally across (shockThermal, seismic, ejectaWork) in
    // ApplyColumnImpactBasin.hpp, so (atmosphericHeating + shockThermal + seismic + ejectaWork) equals
    // deliveredKineticEnergy - escapedEnergy - atmosphericEscapeKineticEnergy.
    const double internalEnergyChange =
        afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules;
    const double expectedInternalEnergyChange = radiogenicInput + solarInput + bolideIncomingEnthalpy +
                                                bolideAtmosphericHeating + bolideShockThermal + bolideSeismic +
                                                bolideEjectaWork - radiatedOutput - escapedAtmosphericEnergy;
    const double energyResidualJoules = std::abs(internalEnergyChange - expectedInternalEnergyChange);
    constexpr double storedEnergyRelativeTolerance = 1.0e-13;
    constexpr double stepEnergyExchangeRelativeTolerance = 2.0e-13;
    constexpr double minimumAbsoluteEnergyToleranceJoules = 1.0e12;
    const double storedEnergyScaleJoules = std::max(
        {std::abs(beforeBalance.totalInternalEnergyJoules), std::abs(afterBalance.totalInternalEnergyJoules), 1.0});
    const double stepEnergyExchangeScaleJoules =
        std::abs(radiogenicInput) + std::abs(solarInput) + std::abs(bolideIncomingEnthalpy) +
        std::abs(bolideAtmosphericHeating) + std::abs(bolideShockThermal) + std::abs(bolideSeismic) +
        std::abs(bolideEjectaWork) + std::abs(radiatedOutput) + std::abs(escapedAtmosphericEnergy);
    const double energyToleranceJoules = std::max({storedEnergyRelativeTolerance * storedEnergyScaleJoules,
                                                   stepEnergyExchangeRelativeTolerance * stepEnergyExchangeScaleJoules,
                                                   minimumAbsoluteEnergyToleranceJoules});
    if (energyResidualJoules > energyToleranceJoules) {
        return std::unexpected(std::format(
            "Energy conservation violated: residual {:.6e} J (tolerance {:.6e} J, stored scale {:.6e} J, "
            "step exchange {:.6e} J)",
            energyResidualJoules, energyToleranceJoules, storedEnergyScaleJoules, stepEnergyExchangeScaleJoules));
    }
    if (outAfterBalance != nullptr) {
        *outAfterBalance = afterBalance;
    }
    return {};
}

std::expected<void, std::string> verifyPlanetColumnStep(const PlanetColumns& before, const PlanetColumns& after,
                                                        core::WorkQueue* workQueue,
                                                        PlanetColumnBalance* outAfterBalance) {
    if (before.grid != after.grid || before.columnCount() != after.columnCount()) {
        return std::unexpected("PlanetColumns carrier grid changed across a committed step");
    }
    const auto beforeBalance = computePlanetColumnBalance(before, workQueue);
    return verifyPlanetColumnStepFromBalance(beforeBalance, after, workQueue, outAfterBalance);
}

} // namespace derivean::simulation::planetColumns
