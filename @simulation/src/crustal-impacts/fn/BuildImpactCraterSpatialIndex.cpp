#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/GardenedRegolithInternal.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalImpacts {
namespace {

[[nodiscard]] double computeMaximumCellCircumradiusMeters(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                          double planetRadiusMeters) noexcept {
    if (surfaceGrid.totalCellCount == 0U || !(planetRadiusMeters > 0.0)) {
        return 0.0;
    }
    const double characteristicSpacing =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(surfaceGrid.totalCellCount));
    return 1.35 * characteristicSpacing;
}

} // namespace

std::array<std::uint32_t, mesoscaleBandCount> computeMesoscaleBandGridResolutions(double planetRadiusMeters) noexcept {
    std::array<std::uint32_t, mesoscaleBandCount> resolutions{};
    const double safeRadius = std::max(planetRadiusMeters, 1000.0);
    // Minimum equal-angle cube-sphere tile width is R * pi / (2 * sqrt(2) * N) ~= 1.11072 * R / N.
    // Requiring minimumWidth >= 2.15 * maxEjectaRadius gives N <= 0.5166 * R / maxEjectaRadius.
    constexpr double safetyCoefficient = std::numbers::pi / (2.0 * std::numbers::sqrt2 * 2.15);
    const double maximumObliqueFactor = computeMaximumObliqueBoundingRadiusFactor();
    for (std::uint32_t bandIndex = 0U; bandIndex < mesoscaleBandCount; ++bandIndex) {
        const double maximumEjectaRadius = 0.5 * mesoscaleBandMaximumDiameterMeters[bandIndex] *
                                           simpleEjectaOuterRadiusMultiple * maximumObliqueFactor;
        const double rawCount = std::floor((safetyCoefficient * safeRadius) / std::max(maximumEjectaRadius, 1.0));
        resolutions[bandIndex] = static_cast<std::uint32_t>(std::clamp(rawCount, 4.0, 32768.0));
    }
    return resolutions;
}

ImpactCraterSpatialIndex buildImpactCraterSpatialIndex(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                       double planetRadiusMeters, const ImpactCraterCatalog& catalog) {
    ImpactCraterSpatialIndex index{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    index.planetRadiusMeters = std::max(planetRadiusMeters, 1.0);
    index.mesoscaleBandGridResolutions = computeMesoscaleBandGridResolutions(index.planetRadiusMeters);
    const double faceArcLengthMeters = 0.5 * std::numbers::pi * index.planetRadiusMeters;
    index.broadRegolithGridResolution =
        std::max<std::uint32_t>(64U, static_cast<std::uint32_t>(std::lround(faceArcLengthMeters / 67.0)));
    index.fineRegolithGridResolution =
        std::max<std::uint32_t>(64U, static_cast<std::uint32_t>(std::lround(faceArcLengthMeters / 29.0)));
    index.broadRegolithCellWidthMeters = faceArcLengthMeters / static_cast<double>(index.broadRegolithGridResolution);
    index.fineRegolithCellWidthMeters = faceArcLengthMeters / static_cast<double>(index.fineRegolithGridResolution);
    index.macroCellOffsets.assign(static_cast<std::size_t>(cellCount) + 1U, 0U);
    index.cellMaximumOneRingFluence.assign(cellCount, 0.0F);
    index.cellMaximumOneRingBandFluence.assign(cellCount, {});
    index.cellGardenedRegolithStrength.assign(cellCount, 0.0);
    if (cellCount == 0U) {
        return index;
    }

    if (catalog.cellMaterialOriginX.size() == cellCount && catalog.cellMaterialOriginY.size() == cellCount &&
        catalog.cellMaterialOriginZ.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            if (catalog.cellMaterialOriginX[cellIndex] != static_cast<float>(direction.coordinateX) ||
                catalog.cellMaterialOriginY[cellIndex] != static_cast<float>(direction.coordinateY) ||
                catalog.cellMaterialOriginZ[cellIndex] != static_cast<float>(direction.coordinateZ)) {
                index.hasAnyMaterialOriginDrift = true;
                break;
            }
        }
        if (index.hasAnyMaterialOriginDrift) {
            index.cellMaterialOriginUnitDirections.resize(cellCount);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                index.cellMaterialOriginUnitDirections[cellIndex] =
                    readCellMaterialOriginDirection(surfaceGrid, catalog, cellIndex);
            }
            index.cellMaterialRigidCoherence =
                detail::computeCellMaterialRigidCoherence(surfaceGrid, catalog, index.cellMaterialOriginUnitDirections);
        }
    }

    if (catalog.cellBakedImpactReliefMeters.size() == cellCount) {
        for (const float bakedRelief : catalog.cellBakedImpactReliefMeters) {
            if (bakedRelief != 0.0F) {
                index.hasAnyBakedImpactRelief = true;
                break;
            }
        }
    }

    bool anyFluence = false;
    if (catalog.cellImpactFluencePerSquareKilometer.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            std::array<float, mesoscaleBandCount> maximumBandFluence{};
            float maximumFluence = static_cast<float>(readCellMaximumActiveFluence(catalog, cellIndex));
            for (std::uint32_t bandIndex = 0U; bandIndex < mesoscaleBandCount; ++bandIndex) {
                maximumBandFluence[bandIndex] =
                    static_cast<float>(readCellMesoscaleBandFluence(catalog, cellIndex, bandIndex));
            }
            const std::uint8_t neighborCount =
                std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[cellIndex][slot];
                if (neighbor < cellCount) {
                    maximumFluence =
                        std::max(maximumFluence, static_cast<float>(readCellMaximumActiveFluence(catalog, neighbor)));
                    for (std::uint32_t bandIndex = 0U; bandIndex < mesoscaleBandCount; ++bandIndex) {
                        maximumBandFluence[bandIndex] =
                            std::max(maximumBandFluence[bandIndex],
                                     static_cast<float>(readCellMesoscaleBandFluence(catalog, neighbor, bandIndex)));
                    }
                }
            }
            index.cellMaximumOneRingFluence[cellIndex] = maximumFluence;
            index.cellMaximumOneRingBandFluence[cellIndex] = maximumBandFluence;
            index.cellGardenedRegolithStrength[cellIndex] =
                detail::computeSubFortyMeterGardenedRegolithStrength(catalog, cellIndex);
            anyFluence = anyFluence || (maximumFluence > 0.0F);
        }
    }

    bool anyMacroCrater = false;
    if (!catalog.macroCraters.empty()) {
        const double gravityMetersPerSecondSquared =
            std::clamp(catalog.referenceGravityMetersPerSecondSquared, 0.1, 100.0);
        index.preparedMacroCraters.resize(catalog.macroCraters.size());
        index.macroMaximumChordSquared.assign(catalog.macroCraters.size(), 0.0);
        const double cellMarginMeters = computeMaximumCellCircumradiusMeters(surfaceGrid, index.planetRadiusMeters);
        std::vector<std::uint32_t> countsByCell(cellCount, 0U);
        std::vector<std::pair<std::uint32_t, std::uint32_t>> cellCraterPairs;
        cellCraterPairs.reserve(catalog.macroCraters.size() * 8U);

        std::vector<std::uint32_t> visitedStamp(cellCount, 0U);
        std::vector<std::uint32_t> frontier;
        frontier.reserve(256U);
        std::uint32_t currentStamp = 0U;

        for (std::uint32_t craterIndex = 0U; craterIndex < catalog.macroCraters.size(); ++craterIndex) {
            const auto& crater = catalog.macroCraters[craterIndex];
            if (!(crater.rimRadiusMeters > 0.0F) || crater.hostCellIndex >= cellCount) {
                continue;
            }
            const double retentionScale =
                std::max(1.0 - std::clamp(static_cast<double>(crater.degradationFraction), 0.0, 1.0), 0.0);
            const double totalRelief =
                (static_cast<double>(crater.excavationDepthMeters) + static_cast<double>(crater.rimHeightMeters)) *
                retentionScale;
            if (static_cast<double>(crater.burialFillMeters) >= totalRelief) {
                continue;
            }
            anyMacroCrater = true;
            const PreparedObliqueCraterGeometry preparedGeometry =
                prepareObliqueCraterGeometry(crater, gravityMetersPerSecondSquared);
            index.preparedMacroCraters[craterIndex] = preparedGeometry;
            const double maximumArcRadians = preparedGeometry.outerBoundingRadiusMeters / index.planetRadiusMeters;
            index.macroMaximumChordSquared[craterIndex] = maximumArcRadians * maximumArcRadians * 1.02;
            const double searchRadiusMeters = preparedGeometry.outerBoundingRadiusMeters + cellMarginMeters;
            const double searchArcRadians = std::min(searchRadiusMeters / index.planetRadiusMeters, std::numbers::pi);
            const double minimumCosine = std::cos(searchArcRadians);
            const core::Vector3Double craterDirection{static_cast<double>(crater.centerDirectionX),
                                                      static_cast<double>(crater.centerDirectionY),
                                                      static_cast<double>(crater.centerDirectionZ)};

            ++currentStamp;
            frontier.clear();
            visitedStamp[crater.hostCellIndex] = currentStamp;
            frontier.push_back(crater.hostCellIndex);

            for (std::size_t cursor = 0U; cursor < frontier.size(); ++cursor) {
                const std::uint32_t cellIndex = frontier[cursor];
                ++countsByCell[cellIndex];
                cellCraterPairs.emplace_back(cellIndex, craterIndex);

                const std::uint8_t neighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[cellIndex][slot];
                    if (neighbor >= cellCount || visitedStamp[neighbor] == currentStamp) {
                        continue;
                    }
                    if (core::computeDotProduct(surfaceGrid.cellDirections[neighbor], craterDirection) >=
                        minimumCosine) {
                        visitedStamp[neighbor] = currentStamp;
                        frontier.push_back(neighbor);
                    }
                }
            }
        }

        std::uint32_t runningOffset = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            index.macroCellOffsets[cellIndex] = runningOffset;
            runningOffset += countsByCell[cellIndex];
        }
        index.macroCellOffsets[cellCount] = runningOffset;
        index.macroIndicesByCell.resize(runningOffset);

        std::vector<std::uint32_t> writeCursor(index.macroCellOffsets.begin(),
                                               index.macroCellOffsets.begin() + cellCount);
        for (const auto& [cellIndex, craterIndex] : cellCraterPairs) {
            index.macroIndicesByCell[writeCursor[cellIndex]++] = craterIndex;
        }
    }

    index.hasAnyActiveCraters = anyFluence || anyMacroCrater;
    return index;
}

} // namespace derivean::simulation::crustalImpacts
