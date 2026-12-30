#pragma once

#include "planet-surface/fn/PackSurfaceAlbedo.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/InternalCdlodElevationHelpers.hpp"
#include "terrain-tile-manager/fn/PackCdlodHeightfieldVertex.hpp"

#include <hwy/highway.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

// Vectorizes central-difference unit normals and Cigolle et al. (2014) octahedral normal packing across CDLOD grids
// using Google Highway 1.4.0 SIMD (see docs/credits.md).
inline void computeCdlodNormalRowSimd(const double* haloRowAbove, const double* haloRowCenter,
                                      const double* haloRowBelow, std::size_t interiorCount,
                                      double inverseDoubleSpacingMeters, glm::vec3* normalsOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    const highway::FixedTag<float, 4> floatQuadTag;

    std::size_t column = 0U;
    for (; column + 4U <= interiorCount; column += 4U) {
        const std::size_t haloIndex = column + 1U;
        const auto westLow = highway::LoadU(doublePairTag, haloRowCenter + haloIndex - 1U);
        const auto eastLow = highway::LoadU(doublePairTag, haloRowCenter + haloIndex + 1U);
        const auto westHigh = highway::LoadU(doublePairTag, haloRowCenter + haloIndex + 1U);
        const auto eastHigh = highway::LoadU(doublePairTag, haloRowCenter + haloIndex + 3U);

        const auto northLow = highway::LoadU(doublePairTag, haloRowAbove + haloIndex);
        const auto southLow = highway::LoadU(doublePairTag, haloRowBelow + haloIndex);
        const auto northHigh = highway::LoadU(doublePairTag, haloRowAbove + haloIndex + 2U);
        const auto southHigh = highway::LoadU(doublePairTag, haloRowBelow + haloIndex + 2U);

        const auto negativeScale = highway::Set(doublePairTag, -inverseDoubleSpacingMeters);
        const auto rawEastLow = highway::Mul(highway::Sub(eastLow, westLow), negativeScale);
        const auto rawEastHigh = highway::Mul(highway::Sub(eastHigh, westHigh), negativeScale);
        const auto rawSouthLow = highway::Mul(highway::Sub(southLow, northLow), negativeScale);
        const auto rawSouthHigh = highway::Mul(highway::Sub(southHigh, northHigh), negativeScale);

        const highway::FixedTag<float, 2> floatPairTag;
        const auto normalEast = highway::Combine(floatQuadTag, highway::DemoteTo(floatPairTag, rawEastHigh),
                                                 highway::DemoteTo(floatPairTag, rawEastLow));
        const auto normalSouth = highway::Combine(floatQuadTag, highway::DemoteTo(floatPairTag, rawSouthHigh),
                                                  highway::DemoteTo(floatPairTag, rawSouthLow));
        const auto one = highway::Set(floatQuadTag, 1.0f);
        const auto lengthSquared =
            highway::MulAdd(normalEast, normalEast, highway::MulAdd(normalSouth, normalSouth, one));
        const auto inverseLength = highway::Div(one, highway::Sqrt(lengthSquared));

        alignas(16) std::array<float, 4U> unitEast{};
        alignas(16) std::array<float, 4U> unitUp{};
        alignas(16) std::array<float, 4U> unitSouth{};
        highway::Store(highway::Mul(normalEast, inverseLength), floatQuadTag, unitEast.data());
        highway::Store(inverseLength, floatQuadTag, unitUp.data());
        highway::Store(highway::Mul(normalSouth, inverseLength), floatQuadTag, unitSouth.data());
        for (std::size_t lane = 0U; lane < 4U; ++lane) {
            normalsOut[column + lane] = glm::vec3{unitEast[lane], unitUp[lane], unitSouth[lane]};
        }
    }
    const double doubleSpacingMeters = 1.0 / inverseDoubleSpacingMeters;
    for (; column < interiorCount; ++column) {
        const std::size_t haloIndex = column + 1U;
        normalsOut[column] =
            computeCdlodCentralDifferenceNormal(haloRowCenter[haloIndex - 1U], haloRowCenter[haloIndex + 1U],
                                                haloRowAbove[haloIndex], haloRowBelow[haloIndex], doubleSpacingMeters);
    }
}

inline void computeCdlodCoarseEvenNormalsSimd(const std::vector<double>& coarseHaloElevations,
                                              double coarseSpacingMeters,
                                              std::vector<glm::vec3>& coarseEvenNormalsOut) noexcept {
    const double inverseDoubleCoarseSpacing = 1.0 / (2.0 * coarseSpacingMeters);
    for (std::uint32_t southEven = 0U; southEven < cdlodCoarseEvenSide; ++southEven) {
        const double* rowAbove =
            coarseHaloElevations.data() + static_cast<std::size_t>(southEven) * cdlodCoarseHaloSide;
        const double* rowCenter = rowAbove + cdlodCoarseHaloSide;
        const double* rowBelow = rowCenter + cdlodCoarseHaloSide;
        glm::vec3* destinationRow =
            coarseEvenNormalsOut.data() + static_cast<std::size_t>(southEven) * cdlodCoarseEvenSide;
        computeCdlodNormalRowSimd(rowAbove, rowCenter, rowBelow, cdlodCoarseEvenSide, inverseDoubleCoarseSpacing,
                                  destinationRow);
    }
}

inline void encodeOctahedralNormalPairBatchSimd(const glm::vec3* fineNormals, const glm::vec3* coarseNormals,
                                                std::size_t vertexCount, glm::vec4* encodedPairsOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<float> floatTag;
    const std::size_t laneCount = highway::Lanes(floatTag);

    const auto encodeBatch = [&](const glm::vec3* sourceNormals, std::size_t baseIndex, float* projectedEastOut,
                                 float* projectedSouthOut) noexcept {
        alignas(64) std::array<float, 16U> inputX{};
        alignas(64) std::array<float, 16U> inputY{};
        alignas(64) std::array<float, 16U> inputZ{};
        for (std::size_t lane = 0U; lane < laneCount; ++lane) {
            const glm::vec3 normal = sourceNormals[baseIndex + lane];
            inputX[lane] = normal.x;
            inputY[lane] = normal.y;
            inputZ[lane] = normal.z;
        }
        const auto rawX = highway::Load(floatTag, inputX.data());
        const auto rawY = highway::Load(floatTag, inputY.data());
        const auto rawZ = highway::Load(floatTag, inputZ.data());
        const auto zero = highway::Zero(floatTag);
        const auto one = highway::Set(floatTag, 1.0f);
        const auto negativeOne = highway::Set(floatTag, -1.0f);
        const auto epsilon = highway::Set(floatTag, 1.0e-12f);

        const auto lengthSquared = highway::MulAdd(rawX, rawX, highway::MulAdd(rawY, rawY, highway::Mul(rawZ, rawZ)));
        const auto validLength = highway::Gt(lengthSquared, epsilon);
        const auto inverseLength =
            highway::IfThenZeroElse(validLength, highway::Div(one, highway::Sqrt(lengthSquared)));
        const auto unitX = highway::IfThenElseZero(validLength, highway::Mul(rawX, inverseLength));
        const auto unitY = highway::IfThenElse(validLength, highway::Mul(rawY, inverseLength), one);
        const auto unitZ = highway::IfThenElseZero(validLength, highway::Mul(rawZ, inverseLength));

        const auto absoluteSum =
            highway::Add(highway::Add(highway::Abs(unitX), highway::Abs(unitY)), highway::Abs(unitZ));
        const auto inverseSum =
            highway::IfThenElse(highway::Gt(absoluteSum, epsilon), highway::Div(one, absoluteSum), one);
        auto projectedX = highway::Mul(unitX, inverseSum);
        auto projectedY = highway::Mul(unitZ, inverseSum);

        const auto lowerHemisphere = highway::Lt(unitY, zero);
        const auto signX = highway::IfThenElse(highway::Ge(projectedX, zero), one, negativeOne);
        const auto signY = highway::IfThenElse(highway::Ge(projectedY, zero), one, negativeOne);
        const auto foldedX = highway::Mul(highway::Sub(one, highway::Abs(projectedY)), signX);
        const auto foldedY = highway::Mul(highway::Sub(one, highway::Abs(projectedX)), signY);
        projectedX = highway::IfThenElse(lowerHemisphere, foldedX, projectedX);
        projectedY = highway::IfThenElse(lowerHemisphere, foldedY, projectedY);

        highway::Store(projectedX, floatTag, projectedEastOut);
        highway::Store(projectedY, floatTag, projectedSouthOut);
    };

    std::size_t index = 0U;
    if (laneCount <= 16U) {
        alignas(64) std::array<float, 16U> fineOctahedralEast{};
        alignas(64) std::array<float, 16U> fineOctahedralSouth{};
        alignas(64) std::array<float, 16U> coarseOctahedralEast{};
        alignas(64) std::array<float, 16U> coarseOctahedralSouth{};
        for (; index + laneCount <= vertexCount; index += laneCount) {
            encodeBatch(fineNormals, index, fineOctahedralEast.data(), fineOctahedralSouth.data());
            encodeBatch(coarseNormals, index, coarseOctahedralEast.data(), coarseOctahedralSouth.data());
            for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                encodedPairsOut[index + lane] = glm::vec4{fineOctahedralEast[lane], fineOctahedralSouth[lane],
                                                          coarseOctahedralEast[lane], coarseOctahedralSouth[lane]};
            }
        }
    }
    for (; index < vertexCount; ++index) {
        const glm::vec2 fineOctahedral = world::encodeOctahedralChartUnitNormal(fineNormals[index]);
        const glm::vec2 coarseOctahedral = world::encodeOctahedralChartUnitNormal(coarseNormals[index]);
        encodedPairsOut[index] = glm::vec4{fineOctahedral.x, fineOctahedral.y, coarseOctahedral.x, coarseOctahedral.y};
    }
}

inline void computeCdlodFineAndCoarseMorphBatchSimd(const std::vector<double>& haloFineElevations,
                                                    std::uint32_t haloGridSide,
                                                    const std::vector<double>& coarseHaloElevations,
                                                    const std::vector<glm::vec3>& coarseEvenNormals,
                                                    double vertexSpacingMeters, std::vector<glm::vec3>& fineNormalsOut,
                                                    std::vector<double>& coarseElevationsOut,
                                                    std::vector<glm::vec4>& encodedOctahedralPairsOut) noexcept {
    thread_local std::vector<glm::vec3> coarseNormalsScratch;
    fineNormalsOut.resize(cdlodTileVertexCount);
    coarseNormalsScratch.resize(cdlodTileVertexCount);
    coarseElevationsOut.resize(cdlodTileVertexCount);
    encodedOctahedralPairsOut.resize(cdlodTileVertexCount);

    const double inverseDoubleFineSpacing = 1.0 / (2.0 * vertexSpacingMeters);
    for (std::uint32_t southIndex = 0U; southIndex < cdlodTileGridPointsPerSide; ++southIndex) {
        const double* rowAbove = haloFineElevations.data() + static_cast<std::size_t>(southIndex) * haloGridSide;
        const double* rowCenter = rowAbove + haloGridSide;
        const double* rowBelow = rowCenter + haloGridSide;
        const std::size_t rowBase = static_cast<std::size_t>(southIndex) * cdlodTileGridPointsPerSide;
        computeCdlodNormalRowSimd(rowAbove, rowCenter, rowBelow, cdlodTileGridPointsPerSide, inverseDoubleFineSpacing,
                                  fineNormalsOut.data() + rowBase);
        for (std::uint32_t eastIndex = 0U; eastIndex < cdlodTileGridPointsPerSide; ++eastIndex) {
            const std::size_t slot = rowBase + eastIndex;
            interpolateCdlodCoarseMorphTarget(eastIndex, southIndex, coarseHaloElevations, coarseEvenNormals,
                                              coarseElevationsOut[slot], coarseNormalsScratch[slot]);
        }
    }
    encodeOctahedralNormalPairBatchSimd(fineNormalsOut.data(), coarseNormalsScratch.data(), cdlodTileVertexCount,
                                        encodedOctahedralPairsOut.data());
}

} // namespace derivean::render::terrainTileManager::detail
