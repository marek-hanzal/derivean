#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>

namespace derivean::simulation::planetColumns::detail {

bool isValidColumnAtIndex(const PlanetColumns& columns, std::size_t columnIndex) noexcept {
    const auto& catalog = columns.impactCraters;
    if (!isValidImpactHistoryTrack(catalog.cellImpactHistoryTracks[columnIndex])) {
        return false;
    }
    if (!catalog.cellMesoscaleBandFluencePerSquareKilometer.empty()) {
        const float referenceFluence = catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[columnIndex];
        if (!std::isfinite(referenceFluence) || referenceFluence < 0.0F) {
            return false;
        }
        const auto& bandFluences = catalog.cellMesoscaleBandFluencePerSquareKilometer[columnIndex];
        const auto& bandTracks = catalog.cellMesoscaleBandHistoryTracks[columnIndex];
        for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
            if (!std::isfinite(bandFluences[bandIndex]) || bandFluences[bandIndex] < 0.0F ||
                !isValidImpactHistoryTrack(bandTracks[bandIndex])) {
                return false;
            }
        }
    }
    const float burialFluenceFloor = catalog.cellImpactBurialFluenceFloor[columnIndex];
    const float burialFluenceCeiling = catalog.cellImpactBurialFluenceCeiling[columnIndex];
    if (!std::isfinite(burialFluenceFloor) || burialFluenceFloor < 0.0F || !std::isfinite(burialFluenceCeiling) ||
        burialFluenceCeiling < 0.0F || burialFluenceFloor > burialFluenceCeiling) {
        return false;
    }
    const double originX = static_cast<double>(catalog.cellMaterialOriginX[columnIndex]);
    const double originY = static_cast<double>(catalog.cellMaterialOriginY[columnIndex]);
    const double originZ = static_cast<double>(catalog.cellMaterialOriginZ[columnIndex]);
    const double materialOriginLengthSquared = originX * originX + originY * originY + originZ * originZ;
    if (!std::isfinite(originX) || !std::isfinite(originY) || !std::isfinite(originZ) ||
        !(materialOriginLengthSquared >= 0.98 && materialOriginLengthSquared <= 1.02)) {
        return false;
    }

    const double silicateCrustMassKilograms =
        columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex];
    const double siliciclasticSubPartitionLimitKilograms =
        silicateCrustMassKilograms + 1.0e-9 * std::max(silicateCrustMassKilograms, 1.0);
    const bool fieldsValid =
        std::isfinite(columns.mantleMassKilograms[columnIndex]) && (columns.mantleMassKilograms[columnIndex] > 0.0) &&
        std::isfinite(columns.basaltMassKilograms[columnIndex]) && columns.basaltMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.felsicMassKilograms[columnIndex]) && columns.felsicMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.coarseSiliciclasticMassKilograms[columnIndex]) &&
        columns.coarseSiliciclasticMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.fineSiliciclasticMassKilograms[columnIndex]) &&
        columns.fineSiliciclasticMassKilograms[columnIndex] >= 0.0 &&
        (columns.coarseSiliciclasticMassKilograms[columnIndex] + columns.fineSiliciclasticMassKilograms[columnIndex]) <=
            siliciclasticSubPartitionLimitKilograms &&
        std::isfinite(columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) &&
        columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.evaporiteThicknessMeters[columnIndex]) &&
        columns.evaporiteThicknessMeters[columnIndex] >= 0.0 &&
        columns.evaporiteThicknessMeters[columnIndex] <= maximumEvaporiteThicknessMeters &&
        std::isfinite(columns.sedimentLithificationFraction[columnIndex]) &&
        columns.sedimentLithificationFraction[columnIndex] >= 0.0 &&
        columns.sedimentLithificationFraction[columnIndex] <= 1.0 &&
        std::isfinite(columns.maficVolcanicEdificeThicknessMeters[columnIndex]) &&
        columns.maficVolcanicEdificeThicknessMeters[columnIndex] >= 0.0 &&
        columns.maficVolcanicEdificeThicknessMeters[columnIndex] <= maximumVolcanicEdificeThicknessMeters &&
        std::isfinite(columns.felsicVolcanicEdificeThicknessMeters[columnIndex]) &&
        columns.felsicVolcanicEdificeThicknessMeters[columnIndex] >= 0.0 &&
        columns.felsicVolcanicEdificeThicknessMeters[columnIndex] <= maximumVolcanicEdificeThicknessMeters &&
        std::isfinite(columns.glacialErosionDepthMeters[columnIndex]) &&
        columns.glacialErosionDepthMeters[columnIndex] >= 0.0 &&
        columns.glacialErosionDepthMeters[columnIndex] <= maximumGlacialErosionDepthMeters &&
        std::isfinite(columns.surfaceIronMassKilograms[columnIndex]) &&
        columns.surfaceIronMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.waterMassKilograms[columnIndex]) && columns.waterMassKilograms[columnIndex] >= 0.0 &&
        std::isfinite(columns.surfaceIceMassKilograms[columnIndex]) &&
        columns.surfaceIceMassKilograms[columnIndex] >= 0.0 &&
        columns.surfaceIceMassKilograms[columnIndex] <= columns.waterMassKilograms[columnIndex] &&
        std::isfinite(columns.surfaceIceFraction[columnIndex]) && columns.surfaceIceFraction[columnIndex] >= 0.0 &&
        columns.surfaceIceFraction[columnIndex] <= 1.0 &&
        ((columns.surfaceIceMassKilograms[columnIndex] > 0.0) == (columns.surfaceIceFraction[columnIndex] > 0.0)) &&
        (columns.waterMassKilograms[columnIndex] > 0.0 ||
         (columns.surfaceIceMassKilograms[columnIndex] == 0.0 && columns.surfaceIceFraction[columnIndex] == 0.0)) &&
        std::isfinite(columns.mantleTemperatureKelvin[columnIndex]) &&
        (columns.mantleTemperatureKelvin[columnIndex] > 0.0) &&
        std::isfinite(columns.crustTemperatureKelvin[columnIndex]) &&
        (columns.crustTemperatureKelvin[columnIndex] > 0.0) &&
        std::isfinite(columns.surfaceTemperatureKelvin[columnIndex]) &&
        (columns.surfaceTemperatureKelvin[columnIndex] > 0.0) &&
        std::isfinite(columns.mantleInternalEnergyJoules[columnIndex]) &&
        columns.mantleInternalEnergyJoules[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustInternalEnergyJoules[columnIndex]) &&
        columns.crustInternalEnergyJoules[columnIndex] >= 0.0 &&
        std::isfinite(columns.surfaceHeatFluxWattsPerSquareMeter[columnIndex]) &&
        std::isfinite(columns.basalHeatFluxWattsPerSquareMeter[columnIndex]) &&
        std::isfinite(columns.lithosphereThicknessMeters[columnIndex]) &&
        (columns.lithosphereThicknessMeters[columnIndex] > 0.0) &&
        std::isfinite(columns.solidificationTimeSeconds[columnIndex]) &&
        std::isfinite(columns.basaltThicknessMeters[columnIndex]) &&
        columns.basaltThicknessMeters[columnIndex] >= 0.0 &&
        std::isfinite(columns.felsicThicknessMeters[columnIndex]) &&
        columns.felsicThicknessMeters[columnIndex] >= 0.0 && std::isfinite(columns.elevationMeters[columnIndex]) &&
        std::isfinite(columns.cratonicKeelThicknessMeters[columnIndex]) &&
        columns.cratonicKeelThicknessMeters[columnIndex] >= 0.0 &&
        std::isfinite(columns.crustAgeSeconds[columnIndex]) && columns.crustAgeSeconds[columnIndex] >= 0.0 &&
        std::isfinite(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex]) &&
        columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] >= 0.0 &&
        std::isfinite(columns.flexuralDeflectionMeters[columnIndex]) &&
        std::isfinite(columns.brittleDamage[columnIndex]) && columns.brittleDamage[columnIndex] >= 0.0 &&
        columns.brittleDamage[columnIndex] <= maximumBrittleDamageValue &&
        std::isfinite(columns.lithosphereFabric[columnIndex]) && columns.lithosphereFabric[columnIndex] >= -1.0 &&
        columns.lithosphereFabric[columnIndex] <= 1.0 && std::isfinite(columns.tectonicStressPascals[columnIndex]) &&
        columns.tectonicStressPascals[columnIndex] >= 0.0 && std::isfinite(columns.strainRatePerSecond[columnIndex]) &&
        columns.strainRatePerSecond[columnIndex] >= 0.0 &&
        std::isfinite(columns.slabPullLoadKilogramsPerSquareMeter[columnIndex]) &&
        columns.slabPullLoadKilogramsPerSquareMeter[columnIndex] >= 0.0 &&
        std::isfinite(columns.slabPullForceNewtonsPerMeter[columnIndex]) &&
        columns.slabPullForceNewtonsPerMeter[columnIndex] >= 0.0 &&
        std::isfinite(columns.slabPullDirectionEast[columnIndex]) &&
        std::isfinite(columns.slabPullDirectionNorth[columnIndex]) &&
        std::isfinite(columns.basalTractionEastPascals[columnIndex]) &&
        std::isfinite(columns.basalTractionNorthPascals[columnIndex]) &&
        std::isfinite(columns.plateVelocityEastMetersPerSecond[columnIndex]) &&
        std::isfinite(columns.plateVelocityNorthMetersPerSecond[columnIndex]) &&
        std::isfinite(columns.mantleBuoyancyPotentialKelvin[columnIndex]) &&
        std::isfinite(columns.mantleVelocityEastMetersPerSecond[columnIndex]) &&
        std::isfinite(columns.mantleVelocityNorthMetersPerSecond[columnIndex]) &&
        std::isfinite(columns.surfaceLiquidFraction[columnIndex]) &&
        columns.surfaceLiquidFraction[columnIndex] >= 0.0 && columns.surfaceLiquidFraction[columnIndex] <= 1.0 &&
        std::isfinite(catalog.cellImpactFluencePerSquareKilometer[columnIndex]) &&
        catalog.cellImpactFluencePerSquareKilometer[columnIndex] >= 0.0F &&
        std::isfinite(catalog.cellImpactBurialDepthMeters[columnIndex]) &&
        catalog.cellImpactBurialDepthMeters[columnIndex] >= 0.0F &&
        std::isfinite(catalog.cellImpactDegradation[columnIndex]) &&
        catalog.cellImpactDegradation[columnIndex] >= 0.0F && catalog.cellImpactDegradation[columnIndex] <= 1.0F &&
        std::isfinite(catalog.cellBakedImpactReliefMeters[columnIndex]);
    if (!fieldsValid) {
        return false;
    }

    // Enforce invertible enthalpy-temperature-melt thermodynamic consistency (E <-> T, phi) on both mantle and crust.
    constexpr double thermodynamicRelativeTolerance = 1.0e-4;
    constexpr double thermodynamicAbsoluteTemperatureToleranceKelvin = 1.0e-6;
    constexpr double liquidFractionConsistencyTolerance = 1.0e-4;

    const auto expectedMantleThermalState = invertMantleSpecificEnthalpy(
        columns.mantleInternalEnergyJoules[columnIndex] / columns.mantleMassKilograms[columnIndex]);
    if (std::abs(columns.mantleTemperatureKelvin[columnIndex] - expectedMantleThermalState.temperatureKelvin) >
        thermodynamicRelativeTolerance * std::max(expectedMantleThermalState.temperatureKelvin, 1.0) +
            thermodynamicAbsoluteTemperatureToleranceKelvin) {
        return false;
    }

    const double totalCrustMassKilograms = columns.basaltMassKilograms[columnIndex] +
                                           columns.felsicMassKilograms[columnIndex] +
                                           columns.surfaceIronMassKilograms[columnIndex];
    if (totalCrustMassKilograms > 0.0) {
        const double felsicMassFraction =
            std::clamp(columns.felsicMassKilograms[columnIndex] / totalCrustMassKilograms, 0.0, 1.0);
        const double ironMassFraction =
            std::clamp(columns.surfaceIronMassKilograms[columnIndex] / totalCrustMassKilograms, 0.0, 1.0);
        const auto expectedCrustThermalState =
            invertCrustSpecificEnthalpy(columns.crustInternalEnergyJoules[columnIndex] / totalCrustMassKilograms,
                                        felsicMassFraction, ironMassFraction);
        if (std::abs(columns.crustTemperatureKelvin[columnIndex] - expectedCrustThermalState.temperatureKelvin) >
                thermodynamicRelativeTolerance * std::max(expectedCrustThermalState.temperatureKelvin, 1.0) +
                    thermodynamicAbsoluteTemperatureToleranceKelvin ||
            std::abs(columns.surfaceLiquidFraction[columnIndex] - expectedCrustThermalState.liquidFraction) >
                liquidFractionConsistencyTolerance) {
            return false;
        }
    } else if (columns.crustInternalEnergyJoules[columnIndex] > 0.0) {
        return false;
    }
    return true;
}

std::expected<void, std::string> validatePlanetColumnsEdges(const PlanetColumns& columns, core::WorkQueue* workQueue) {
    const std::size_t edgeCount = columns.grid->edges.size();
    const std::size_t edgeChunkSize = chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t edgeChunkCount = computeDeterministicChunkCount(edgeCount, edgeChunkSize);
    DeterministicChunkBuffer<std::size_t> chunkFirstFailedEdgeBuffer(edgeChunkCount, edgeCount);
    std::size_t* chunkFirstFailedEdge = chunkFirstFailedEdgeBuffer.data();
    dispatchDeterministicChunks(edgeCount, edgeChunkSize, workQueue,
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
        if (chunkFirstFailedEdge[chunkIndex] < edgeCount) {
            return std::unexpected(
                std::format("PlanetColumns validation failed at edge {}", chunkFirstFailedEdge[chunkIndex]));
        }
    }
    return {};
}

} // namespace derivean::simulation::planetColumns::detail
