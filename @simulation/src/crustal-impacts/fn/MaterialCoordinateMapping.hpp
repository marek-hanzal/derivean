#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

inline constexpr double mesoscaleGardeningFadeStartSaturationMultiple = 0.5;
inline constexpr double mesoscaleGardeningHorizonSaturationMultiple = 2.0;
inline constexpr std::uint32_t mesoscaleSlotsPerFluenceBin = 6U;
inline constexpr std::size_t maximumOneRingActiveFluenceBinCount = 32U;

[[nodiscard]] core::Vector3Double readCellMaterialOriginDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t cellIndex) noexcept;
[[nodiscard]] std::uint32_t readCellSurfaceGenerationId(const ImpactCraterCatalog& catalog,
                                                        std::uint32_t cellIndex) noexcept;
[[nodiscard]] bool hasCellSynchronizedMesoscaleBandData(const ImpactCraterCatalog& catalog,
                                                        std::uint32_t cellIndex) noexcept;
[[nodiscard]] double readCellMesoscaleBandFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                  std::uint32_t bandIndex) noexcept;
[[nodiscard]] double readCellMaximumActiveFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex) noexcept;

void appendCellImpactHistoryKnot(CellImpactHistoryTrack& track, double fluencePerSquareKilometer,
                                 double cumulativeBurialDepthMeters, double cumulativeDegradationOpticalDepth) noexcept;
void evaluateCellImpactHistoryTrackAtArrival(const CellImpactHistoryTrack& track, double arrivalFluence,
                                             double& postArrivalBurialMetersOut,
                                             double& postArrivalOpticalDepthOut) noexcept;
[[nodiscard]] double evaluateBurialFillForArrivalFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                         double arrivalFluence) noexcept;
[[nodiscard]] double evaluateDegradationForArrivalFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                          double arrivalFluence) noexcept;
void evaluateBurialAndDegradationForArrivalFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                   double arrivalFluence, double& burialFillMetersOut,
                                                   double& degradationFractionOut) noexcept;
void evaluateBurialAndDegradationForBandArrivalFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                       std::uint32_t bandIndex, double arrivalFluence,
                                                       double& burialFillMetersOut,
                                                       double& degradationFractionOut) noexcept;
[[nodiscard]] double evaluateMesoscaleImpactGardeningRetention(double elapsedFluenceSinceArrival,
                                                               double saturationFluence) noexcept;

[[nodiscard]] std::uint32_t collectOneRingActiveFluenceBins(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t nearestCellIndex, std::uint32_t generationIdentifier, double saturationFluence,
    std::array<std::uint64_t, maximumOneRingActiveFluenceBinCount>& activeBinsOut,
    std::uint32_t bandIndex = mesoscaleBandCount) noexcept;
[[nodiscard]] bool hasOneRingGenerationAndFluenceBin(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                     const ImpactCraterCatalog& catalog, std::uint32_t nearestCellIndex,
                                                     std::uint32_t generationIdentifier, double saturationFluence,
                                                     std::uint64_t targetBinIndex,
                                                     std::uint32_t bandIndex = mesoscaleBandCount) noexcept;
[[nodiscard]] std::uint32_t collectOneRingActiveSurfaceGenerations(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t centerCellIndex, std::array<std::uint32_t, 8U>& generationsOut) noexcept;

[[nodiscard]] core::Vector3Double rotateDirectionMinimal(const core::Vector3Double& fromUnit,
                                                         const core::Vector3Double& toUnit,
                                                         const core::Vector3Double& vectorToRotate) noexcept;
[[nodiscard]] bool areVoronoiCellsAdjacent(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                           std::uint32_t firstCellIndex, std::uint32_t secondCellIndex) noexcept;
[[nodiscard]] std::uint32_t resolveMaterialInverseSeedCell(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                           const ImpactCraterCatalog& catalog,
                                                           std::uint32_t targetGenerationIdentifier,
                                                           std::uint32_t worldHintCellIndex) noexcept;
void locateEnclosingDelaunayTriangleFast(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                         const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex,
                                         std::array<std::uint32_t, 3U>& vertexCellsOut,
                                         std::array<double, 3U>& vertexWeightsOut) noexcept;
[[nodiscard]] std::array<double, 3U> canonicalizeDelaunayBarycentricWeights(
    const std::array<double, 3U>& barycentricWeights) noexcept;
[[nodiscard]] core::Vector3Double evaluateWorldToMaterialDirectionForCanonicalTriangle(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& worldUnitDirection, std::uint32_t nearestCellIndex,
    std::uint32_t targetGenerationIdentifier, bool hasMaterialOriginDrift,
    const std::vector<core::Vector3Double>* preNormalizedOrigins, const std::array<std::uint32_t, 3U>& vertexCells,
    const std::array<double, 3U>& canonicalWeights) noexcept;
[[nodiscard]] core::Vector3Double evaluateWorldToMaterialDirectionForGeneration(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& worldUnitDirection, std::uint32_t nearestCellIndex,
    std::uint32_t targetGenerationIdentifier, bool hasMaterialOriginDrift,
    const std::vector<core::Vector3Double>* preNormalizedOrigins = nullptr,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr) noexcept;
[[nodiscard]] core::Vector3Double mapMaterialDirectionToWorldDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& materialUnitDirection, std::uint32_t targetGenerationIdentifier,
    std::uint32_t worldHintCellIndex, bool hasMaterialOriginDrift,
    const std::vector<core::Vector3Double>* preNormalizedOrigins = nullptr) noexcept;
[[nodiscard]] double evaluateBakedImpactReliefAtDirection(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                          const ImpactCraterCatalog& catalog,
                                                          const core::Vector3Double& unitDirection) noexcept;

} // namespace derivean::simulation::crustalImpacts
