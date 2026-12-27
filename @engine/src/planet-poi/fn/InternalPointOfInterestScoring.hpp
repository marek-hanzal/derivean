#pragma once

#include "column-tectonics/fn/EvaluateColumnDeformationField.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>
#include <vector>

namespace derivean::engine::planetPointOfInterest::detail {

inline constexpr double minimumEdificeThicknessMeters = 200.0;
inline constexpr double maximumGlobalMoltenFractionForLocalizedVents = 0.50;
inline constexpr double minimumLocalizedVentLiquidFraction = 0.05;
inline constexpr double minimumLocalizedVentTemperatureKelvin = 950.0;
inline constexpr double activeVentHeatFluxThresholdWattsPerSquareMeter = 0.25;
inline constexpr double minimumFaultDamageThreshold = 0.35;
inline constexpr double minimumFaultScarpDamageThreshold = 0.55;
inline constexpr double minimumActiveFaultStrainRatePerSecond = 2.0e-16;
inline constexpr double minimumFaultScarpReliefContrastMeters = 500.0;
inline constexpr double faultMoltenLiquidFractionCeiling = 0.25;
inline constexpr double faultMoltenTemperatureCeilingKelvin = 1'100.0;

struct ScoredColumn {
    std::uint32_t columnIndex = 0U;
    double score = 0.0;
};

struct MagmaticActivitySummary {
    double maficEdificeMeters = 0.0;
    double felsicEdificeMeters = 0.0;
    double totalEdificeMeters = 0.0;
    double liquidFraction = 0.0;
    double surfaceTemperatureKelvin = 0.0;
    bool isActiveVent = false;
};

struct BrittleFaultZoneSummary {
    double damage = 0.0;
    double reliefContrastMeters = 0.0;
    std::string_view regimeLabel = "Fracture scarp";
};

[[nodiscard]] inline double readColumnDouble(const std::vector<double>& values, std::uint32_t columnIndex) noexcept {
    if (columnIndex >= values.size()) {
        return 0.0;
    }
    const double value = values[columnIndex];
    return std::isfinite(value) ? value : 0.0;
}

[[nodiscard]] inline bool isLocalColumnExtremum(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                std::span<const double> values, std::uint32_t columnIndex,
                                                bool findMaximum) noexcept {
    if (columnIndex >= values.size() || columnIndex >= grid.cellPolygonVertexCounts.size()) {
        return false;
    }
    const double centerValue = values[columnIndex];
    if (!std::isfinite(centerValue)) {
        return false;
    }
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        if (neighborIndex >= values.size() || !std::isfinite(values[neighborIndex])) {
            continue;
        }
        const double neighborValue = values[neighborIndex];
        if (findMaximum ? (neighborValue > centerValue) : (neighborValue < centerValue)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline double computeNeighborElevationContrastMeters(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                                   std::span<const double> elevationsMeters,
                                                                   std::uint32_t columnIndex) noexcept {
    if (columnIndex >= elevationsMeters.size() || columnIndex >= grid.cellPolygonVertexCounts.size()) {
        return 0.0;
    }
    const double centerElevation = elevationsMeters[columnIndex];
    if (!std::isfinite(centerElevation)) {
        return 0.0;
    }
    double maximumContrast = 0.0;
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
        if (neighborIndex >= elevationsMeters.size() || !std::isfinite(elevationsMeters[neighborIndex])) {
            continue;
        }
        maximumContrast = std::max(maximumContrast, std::abs(elevationsMeters[neighborIndex] - centerElevation));
    }
    return maximumContrast;
}

[[nodiscard]] inline std::vector<std::uint32_t> selectSeparatedColumns(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::vector<ScoredColumn> candidates, std::size_t maximumCount,
    double separationCosine) {
    std::ranges::sort(candidates, [](const ScoredColumn& left, const ScoredColumn& right) noexcept {
        return left.score != right.score ? (left.score > right.score) : (left.columnIndex < right.columnIndex);
    });
    std::vector<std::uint32_t> selected;
    selected.reserve(maximumCount);
    for (const auto& candidate : candidates) {
        if (selected.size() >= maximumCount) {
            break;
        }
        bool tooClose = false;
        const auto& direction = grid.cellDirections[candidate.columnIndex];
        for (const std::uint32_t chosen : selected) {
            if (core::computeDotProduct(direction, grid.cellDirections[chosen]) > separationCosine) {
                tooClose = true;
                break;
            }
        }
        if (!tooClose) {
            selected.push_back(candidate.columnIndex);
        }
    }
    return selected;
}

[[nodiscard]] inline std::vector<double> computeMagmaticCenterScores(
    const simulation::planetColumns::PlanetColumns& columns, std::vector<MagmaticActivitySummary>& summariesOut) {
    const std::uint32_t count = columns.columnCount();
    std::vector<double> scores(count, 0.0);
    summariesOut.assign(count, MagmaticActivitySummary{});
    if (count == 0U || !columns.grid) {
        return scores;
    }
    double totalLiquidFractionSum = 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        totalLiquidFractionSum += surfaceExplorer::readColumnEffectiveSurfaceLiquidFraction(columns, columnIndex);
    }
    const bool allowLocalizedVents =
        (totalLiquidFractionSum / static_cast<double>(count)) < maximumGlobalMoltenFractionForLocalizedVents;
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double maficMeters =
            std::max(0.0, readColumnDouble(columns.maficVolcanicEdificeThicknessMeters, columnIndex));
        const double felsicMeters =
            std::max(0.0, readColumnDouble(columns.felsicVolcanicEdificeThicknessMeters, columnIndex));
        const double totalEdificeMeters = maficMeters + felsicMeters;
        const double liquidFraction = surfaceExplorer::readColumnEffectiveSurfaceLiquidFraction(columns, columnIndex);
        const double surfaceTemperatureKelvin = readColumnDouble(columns.surfaceTemperatureKelvin, columnIndex);
        const double heatFluxWattsPerSquareMeter =
            std::max(0.0, readColumnDouble(columns.surfaceHeatFluxWattsPerSquareMeter, columnIndex));
        const bool hasConstructiveEdifice = totalEdificeMeters >= minimumEdificeThicknessMeters;
        const bool hasLocalizedVent = allowLocalizedVents && liquidFraction >= minimumLocalizedVentLiquidFraction &&
                                      surfaceTemperatureKelvin >= minimumLocalizedVentTemperatureKelvin;
        if (!hasConstructiveEdifice && !hasLocalizedVent) {
            continue;
        }
        const double edificeSignal = hasConstructiveEdifice ? (totalEdificeMeters / 500.0) : 0.0;
        const double ventSignal =
            hasLocalizedVent ? (2.0 + 3.0 * liquidFraction +
                                std::max(0.0, surfaceTemperatureKelvin - minimumLocalizedVentTemperatureKelvin) / 500.0)
                             : 0.0;
        scores[columnIndex] = edificeSignal + ventSignal + 0.1 * std::log1p(heatFluxWattsPerSquareMeter);
        summariesOut[columnIndex] = MagmaticActivitySummary{
            .maficEdificeMeters = maficMeters,
            .felsicEdificeMeters = felsicMeters,
            .totalEdificeMeters = totalEdificeMeters,
            .liquidFraction = liquidFraction,
            .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
            .isActiveVent =
                hasLocalizedVent || (hasConstructiveEdifice &&
                                     heatFluxWattsPerSquareMeter > activeVentHeatFluxThresholdWattsPerSquareMeter),
        };
    }
    return scores;
}

[[nodiscard]] inline std::vector<double> computeBrittleFaultZoneScores(
    const simulation::planetColumns::PlanetColumns& columns, std::vector<BrittleFaultZoneSummary>& summariesOut) {
    const std::uint32_t count = columns.columnCount();
    std::vector<double> scores(count, 0.0);
    summariesOut.assign(count, BrittleFaultZoneSummary{});
    if (count == 0U || !columns.grid) {
        return scores;
    }
    const auto& grid = *columns.grid;
    const auto deformation = simulation::columnTectonics::evaluateColumnDeformationField(columns);
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double liquidFraction = surfaceExplorer::readColumnEffectiveSurfaceLiquidFraction(columns, columnIndex);
        const double surfaceTemperatureKelvin = readColumnDouble(columns.surfaceTemperatureKelvin, columnIndex);
        if (liquidFraction >= faultMoltenLiquidFractionCeiling ||
            surfaceTemperatureKelvin >= faultMoltenTemperatureCeilingKelvin) {
            continue;
        }
        const double incidentDamage = columnIndex < deformation.maximumIncidentEdgeDamage.size()
                                          ? static_cast<double>(deformation.maximumIncidentEdgeDamage[columnIndex])
                                          : 0.0;
        const double damage =
            std::clamp(std::max(readColumnDouble(columns.brittleDamage, columnIndex), incidentDamage), 0.0, 1.0);
        if (damage < minimumFaultDamageThreshold) {
            continue;
        }
        const double convergence = columnIndex < deformation.signedConvergencePerSecond.size()
                                       ? static_cast<double>(deformation.signedConvergencePerSecond[columnIndex])
                                       : 0.0;
        const double shear = columnIndex < deformation.deviatoricShearRatePerSecond.size()
                                 ? static_cast<double>(deformation.deviatoricShearRatePerSecond[columnIndex])
                                 : 0.0;
        const double strainRate = std::max(
            {std::abs(convergence), shear, std::abs(readColumnDouble(columns.strainRatePerSecond, columnIndex))});
        const double reliefContrastMeters =
            computeNeighborElevationContrastMeters(grid, columns.elevationMeters, columnIndex);
        const bool hasActiveStrain = strainRate >= minimumActiveFaultStrainRatePerSecond;
        const bool hasMajorScarp =
            damage >= minimumFaultScarpDamageThreshold && reliefContrastMeters >= minimumFaultScarpReliefContrastMeters;
        if (!hasActiveStrain && !hasMajorScarp) {
            continue;
        }
        std::string_view regimeLabel = "Fracture scarp";
        if (std::abs(convergence) >= shear && convergence >= minimumActiveFaultStrainRatePerSecond) {
            regimeLabel = "Convergent fault";
        } else if (std::abs(convergence) >= shear && convergence <= -minimumActiveFaultStrainRatePerSecond) {
            regimeLabel = "Extensional fault";
        } else if (shear >= minimumActiveFaultStrainRatePerSecond) {
            regimeLabel = "Transform fault";
        }
        scores[columnIndex] = damage * (1.0 + 0.75 * std::log1p(strainRate / minimumActiveFaultStrainRatePerSecond) +
                                        0.50 * std::min(reliefContrastMeters / 2'000.0, 2.5));
        summariesOut[columnIndex] = BrittleFaultZoneSummary{
            .damage = damage,
            .reliefContrastMeters = reliefContrastMeters,
            .regimeLabel = regimeLabel,
        };
    }
    return scores;
}

} // namespace derivean::engine::planetPointOfInterest::detail
