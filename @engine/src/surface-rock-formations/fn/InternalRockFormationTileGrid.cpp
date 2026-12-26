#include "surface-rock-formations/fn/InternalRockFormationTileGrid.hpp"

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"
#include "surface-rock-formations/fn/InternalRockFormationDistancePrimitives.hpp"
#include "surface-rock-formations/fn/InternalRockFormationGeologicalStructure.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceRockFormations::detail {
namespace {

struct BilinearGridStencil {
    const RockFormationColumnNode* corner00 = nullptr;
    const RockFormationColumnNode* corner10 = nullptr;
    const RockFormationColumnNode* corner01 = nullptr;
    const RockFormationColumnNode* corner11 = nullptr;
    double fractionX = 0.0;
    double fractionZ = 0.0;
    double weight00 = 1.0;
    double weight10 = 0.0;
    double weight01 = 0.0;
    double weight11 = 0.0;

    template <typename Extractor> [[nodiscard]] double blend(Extractor&& extract) const noexcept {
        return weight00 * extract(*corner00) + weight10 * extract(*corner10) + weight01 * extract(*corner01) +
               weight11 * extract(*corner11);
    }

    template <typename Extractor> [[nodiscard]] float blendFloat(Extractor&& extract) const noexcept {
        return static_cast<float>(blend(extract));
    }
};

[[nodiscard]] BilinearGridStencil resolveBilinearStencil(const RockFormationBasalColumnGrid& grid,
                                                         glm::dvec2 chartPositionMeters) noexcept {
    const double scaledX = (chartPositionMeters.x - grid.gridOriginChartMeters.x) / grid.nodeSpacingMeters;
    const double scaledZ = (chartPositionMeters.y - grid.gridOriginChartMeters.y) / grid.nodeSpacingMeters;
    const double clampedX = std::clamp(scaledX, 0.0, static_cast<double>(grid.nodeCountX - 1U));
    const double clampedZ = std::clamp(scaledZ, 0.0, static_cast<double>(grid.nodeCountZ - 1U));
    const auto indexX0 =
        std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(clampedX)), grid.nodeCountX - 2U);
    const auto indexZ0 =
        std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(clampedZ)), grid.nodeCountZ - 2U);
    const double fractionX = clampedX - static_cast<double>(indexX0);
    const double fractionZ = clampedZ - static_cast<double>(indexZ0);
    const std::size_t rowStride = static_cast<std::size_t>(grid.nodeCountX);
    return BilinearGridStencil{
        .corner00 = &grid.nodes[static_cast<std::size_t>(indexZ0) * rowStride + indexX0],
        .corner10 = &grid.nodes[static_cast<std::size_t>(indexZ0) * rowStride + indexX0 + 1U],
        .corner01 = &grid.nodes[static_cast<std::size_t>(indexZ0 + 1U) * rowStride + indexX0],
        .corner11 = &grid.nodes[static_cast<std::size_t>(indexZ0 + 1U) * rowStride + indexX0 + 1U],
        .fractionX = fractionX,
        .fractionZ = fractionZ,
        .weight00 = (1.0 - fractionX) * (1.0 - fractionZ),
        .weight10 = fractionX * (1.0 - fractionZ),
        .weight01 = (1.0 - fractionX) * fractionZ,
        .weight11 = fractionX * fractionZ,
    };
}

} // namespace

RockFormationBasalColumnGrid sampleRockFormationBasalColumnGrid(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 tileOriginChartMeters, double opticalFilterWidthMeters,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    double horizontalGhostMarginMeters) {
    RockFormationBasalColumnGrid grid{};
    constexpr double spacingMeters = rockFormationBasalGridSpacingMeters;
    const auto interiorIntervals =
        static_cast<std::uint32_t>(std::llround(rockFormationTileSizeMeters / spacingMeters));
    const auto borderRings = static_cast<std::uint32_t>(
        std::max(1.0, std::ceil(std::max(horizontalGhostMarginMeters, spacingMeters) / spacingMeters)));
    const double borderExtentMeters = static_cast<double>(borderRings) * spacingMeters;
    grid.gridOriginChartMeters = tileOriginChartMeters - glm::dvec2{borderExtentMeters, borderExtentMeters};
    grid.nodeSpacingMeters = spacingMeters;
    grid.nodeCountX = interiorIntervals + 2U * borderRings + 1U;
    grid.nodeCountZ = interiorIntervals + 2U * borderRings + 1U;
    grid.nodes.resize(static_cast<std::size_t>(grid.nodeCountX) * static_cast<std::size_t>(grid.nodeCountZ));

    const std::uint32_t centerNodeX = grid.nodeCountX / 2U;
    const std::uint32_t centerNodeZ = grid.nodeCountZ / 2U;
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const bool needsOverlayElevationSample = planetary.hasImpactCraters || planetary.hasSolidifiedBasaltCrust;

    for (std::uint32_t nodeZ = 0U; nodeZ < grid.nodeCountZ; ++nodeZ) {
        for (std::uint32_t nodeX = 0U; nodeX < grid.nodeCountX; ++nodeX) {
            const glm::dvec2 chartPoint =
                grid.gridOriginChartMeters +
                glm::dvec2{static_cast<double>(nodeX), static_cast<double>(nodeZ)} * spacingMeters;
            const glm::dvec2 slope = chartPoint / radiusMeters;
            const glm::dvec3 directionUnit =
                glm::normalize(surfaceExplorer::surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
            const auto located = surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(
                planetary, directionUnit, triangleHint, false, singleTriangleRegion);

            double overrideElevation = -1.0e30;
            if (needsOverlayElevationSample) {
                double sampledElevation = 0.0;
                const auto elevationSample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                    planetary, directionUnit, triangleHint, &sampledElevation, nullptr, regionalImpactCraters, true,
                    singleTriangleRegion, opticalFilterWidthMeters);
                overrideElevation = elevationSample.oceanSurfaceDecomposition.hasWater
                                        ? elevationSample.oceanSurfaceDecomposition.solidBedElevationMeters
                                        : sampledElevation;
            }
            const RockFormationPointLandformContext pointContext =
                evaluateRockFormationPointContext(planetary, located, directionUnit, overrideElevation);
            const double floorElevation = pointContext.localElevationMeters;
            const RockFormationProvinceWeights& weights = pointContext.provinceWeights;
            const glm::dvec2 strikeAxisChart = projectStrikeDirectionToChartBasis(
                explorer, radiusMeters, chartPoint, directionUnit, weights.strikeEast, weights.strikeNorth);

            glm::vec3 rockAlbedo = located.fallbackAlbedo;
            surfaceExplorer::SurfaceOpticalProperties rockOptics{};
            evaluateRockFormationCliffOptics(planetary, pointContext, directionUnit, floorElevation,
                                             static_cast<double>(located.surfaceTemperatureKelvin),
                                             static_cast<double>(located.liquidMassFraction), opticalFilterWidthMeters,
                                             rockAlbedo, rockOptics);

            const std::size_t nodeIndex = static_cast<std::size_t>(nodeZ) * static_cast<std::size_t>(grid.nodeCountX) +
                                          static_cast<std::size_t>(nodeX);
            grid.nodes[nodeIndex] = RockFormationColumnNode{
                .floorElevationMeters = floorElevation,
                .provinceWeights = weights,
                .strikeAxisChart = strikeAxisChart,
                .rockAlbedoRgb = rockAlbedo,
                .surfaceTemperatureKelvin = located.surfaceTemperatureKelvin,
                .opticalProperties =
                    surfaceExplorer::sanitizeSurfaceOpticalProperties(rockOptics, located.surfaceTemperatureKelvin),
            };
            if (weights.hasActiveFormation()) {
                grid.hasAnyActiveFormation = true;
                grid.maximumFormationHeightMeters =
                    std::max(grid.maximumFormationHeightMeters, weights.maximumFormationHeightMeters);
            }
            grid.minimumFloorElevationMeters = std::min(grid.minimumFloorElevationMeters, floorElevation);
            grid.maximumFloorElevationMeters = std::max(grid.maximumFloorElevationMeters, floorElevation);
            if (nodeX == centerNodeX && nodeZ == centerNodeZ) {
                grid.centerProcessSample = pointContext.processSample;
                grid.centerStrikeAxisChart = strikeAxisChart;
            }
        }
    }
    return grid;
}

RockFormationBasalGeometrySample interpolateRockFormationBasalGeometry(const RockFormationBasalColumnGrid& grid,
                                                                       glm::dvec2 chartPositionMeters) noexcept {
    const BilinearGridStencil stencil = resolveBilinearStencil(grid, chartPositionMeters);
    const double inverseSpacing = 1.0 / grid.nodeSpacingMeters;
    const double floor00 = stencil.corner00->floorElevationMeters;
    const double floor10 = stencil.corner10->floorElevationMeters;
    const double floor01 = stencil.corner01->floorElevationMeters;
    const double floor11 = stencil.corner11->floorElevationMeters;
    RockFormationBasalGeometrySample output{};
    output.floorElevationMeters = stencil.blend([](const auto& node) noexcept {
        return node.floorElevationMeters;
    });
    output.floorSlopeEast =
        ((1.0 - stencil.fractionZ) * (floor10 - floor00) + stencil.fractionZ * (floor11 - floor01)) * inverseSpacing;
    output.floorSlopeSouth =
        ((1.0 - stencil.fractionX) * (floor01 - floor00) + stencil.fractionX * (floor11 - floor10)) * inverseSpacing;
    auto& weights = output.provinceWeights;
    weights.sandstoneRockCityWeight = stencil.blend([](const auto& node) noexcept {
        return node.provinceWeights.sandstoneRockCityWeight;
    });
    weights.karstTowerWeight = stencil.blend([](const auto& node) noexcept {
        return node.provinceWeights.karstTowerWeight;
    });
    weights.seaCliffArchWeight = stencil.blend([](const auto& node) noexcept {
        return node.provinceWeights.seaCliffArchWeight;
    });
    weights.alpineCragWeight = stencil.blend([](const auto& node) noexcept {
        return node.provinceWeights.alpineCragWeight;
    });
    weights.escarpmentLedgeWeight = stencil.blend([](const auto& node) noexcept {
        return node.provinceWeights.escarpmentLedgeWeight;
    });
    weights.bedrockOutcropTorWeight = stencil.blend([](const auto& node) noexcept {
        return node.provinceWeights.bedrockOutcropTorWeight;
    });
    weights.maximumFormationHeightMeters = stencil.blend([](const auto& node) noexcept {
        return node.provinceWeights.maximumFormationHeightMeters;
    });
    weights.waterSurfaceElevationMeters = stencil.blend([](const auto& node) noexcept {
        return node.provinceWeights.waterSurfaceElevationMeters;
    });
    const glm::dvec2 baseStrike = stencil.corner00->strikeAxisChart;
    const auto alignCornerStrike = [baseStrike](glm::dvec2 cornerStrike) noexcept {
        return glm::dot(cornerStrike, baseStrike) < 0.0 ? -cornerStrike : cornerStrike;
    };
    const glm::dvec2 strike10 = alignCornerStrike(stencil.corner10->strikeAxisChart);
    const glm::dvec2 strike01 = alignCornerStrike(stencil.corner01->strikeAxisChart);
    const glm::dvec2 strike11 = alignCornerStrike(stencil.corner11->strikeAxisChart);
    output.strikeAxisChart = canonicalizeStrikeAxisChart(stencil.weight00 * baseStrike + stencil.weight10 * strike10 +
                                                         stencil.weight01 * strike01 + stencil.weight11 * strike11);
    return output;
}

RockFormationBasalOpticsSample interpolateRockFormationBasalOptics(const RockFormationBasalColumnGrid& grid,
                                                                   glm::dvec2 chartPositionMeters) noexcept {
    const BilinearGridStencil stencil = resolveBilinearStencil(grid, chartPositionMeters);
    return RockFormationBasalOpticsSample{
        .floorElevationMeters = stencil.blend([](const auto& node) noexcept {
            return node.floorElevationMeters;
        }),
        .rockAlbedoRgb = static_cast<float>(stencil.weight00) * stencil.corner00->rockAlbedoRgb +
                         static_cast<float>(stencil.weight10) * stencil.corner10->rockAlbedoRgb +
                         static_cast<float>(stencil.weight01) * stencil.corner01->rockAlbedoRgb +
                         static_cast<float>(stencil.weight11) * stencil.corner11->rockAlbedoRgb,
        .surfaceTemperatureKelvin = stencil.blendFloat([](const auto& node) noexcept {
            return node.surfaceTemperatureKelvin;
        }),
        .opticalProperties =
            {
                .roughness = stencil.blendFloat([](const auto& node) noexcept {
                    return node.opticalProperties.roughness;
                }),
                .wetness = stencil.blendFloat([](const auto& node) noexcept {
                    return node.opticalProperties.wetness;
                }),
                .exposedBedrockStrata = stencil.blendFloat([](const auto& node) noexcept {
                    return node.opticalProperties.exposedBedrockStrata;
                }),
                .snowIceCover = stencil.blendFloat([](const auto& node) noexcept {
                    return node.opticalProperties.snowIceCover;
                }),
                .mineralGrainScale = stencil.blendFloat([](const auto& node) noexcept {
                    return node.opticalProperties.mineralGrainScale;
                }),
            },
    };
}

} // namespace derivean::engine::surfaceRockFormations::detail
