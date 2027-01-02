// Separable 2D compile-time Chebyshev tiled bicubic Estrin tensor (4x4 float tiles = 64 B/tile, 15 FMAs, 4 parallel
// latency levels = ~12 cycles on wide FP pipelines). See Clenshaw (1955) and Mason & Handscomb (2003) in
// docs/credits.md.
#pragma once

#include "thermodynamics/fn/ChebyshevApproximation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::thermodynamics {

struct BicubicChebyshevTile {
    std::array<std::array<float, 4U>, 4U> monomialCoefficients{};
};

template <std::size_t FirstTileCount, std::size_t SecondTileCount> struct TiledBicubicChebyshevTensor {
    std::array<std::array<BicubicChebyshevTile, SecondTileCount>, FirstTileCount> tiles{};
    double firstLowerBound = 0.0;
    double firstUpperBound = 1.0;
    double firstInverseTileWidth = 1.0;
    double secondLowerBound = 0.0;
    double secondUpperBound = 1.0;
    double secondInverseTileWidth = 1.0;
};

// Projects a smooth 2D function onto Chebyshev roots on one tile and converts to exact bicubic monomial form.
template <typename FunctionType>
[[nodiscard]] consteval BicubicChebyshevTile buildBicubicChebyshevTile(double firstLowerBound, double firstUpperBound,
                                                                       double secondLowerBound, double secondUpperBound,
                                                                       FunctionType&& function) noexcept {
    constexpr std::size_t nodeCount = 4U;
    constexpr double pi = std::numbers::pi;
    constexpr double angleStep = pi / 8.0;
    constexpr double scale = 0.5;
    const double firstMidpoint = 0.5 * (firstLowerBound + firstUpperBound);
    const double firstHalfSpan = 0.5 * (firstUpperBound - firstLowerBound);
    const double secondMidpoint = 0.5 * (secondLowerBound + secondUpperBound);
    const double secondHalfSpan = 0.5 * (secondUpperBound - secondLowerBound);

    std::array<double, nodeCount> firstNodes{};
    std::array<double, nodeCount> secondNodes{};
    for (std::size_t index = 0U; index < nodeCount; ++index) {
        const double node = compileTimeCosine(static_cast<double>(2U * index + 1U) * angleStep);
        firstNodes[index] = firstMidpoint + firstHalfSpan * node;
        secondNodes[index] = secondMidpoint + secondHalfSpan * node;
    }

    std::array<std::array<double, nodeCount>, nodeCount> secondMonomialRows{};
    for (std::size_t firstIndex = 0U; firstIndex < nodeCount; ++firstIndex) {
        std::array<double, nodeCount> samples{};
        for (std::size_t secondIndex = 0U; secondIndex < nodeCount; ++secondIndex) {
            samples[secondIndex] = function(firstNodes[firstIndex], secondNodes[secondIndex]);
        }
        std::array<double, nodeCount> chebyshevRow{};
        for (std::size_t degreeIndex = 0U; degreeIndex < nodeCount; ++degreeIndex) {
            double rowSum = 0.0;
            for (std::size_t secondIndex = 0U; secondIndex < nodeCount; ++secondIndex) {
                const double angle =
                    static_cast<double>(degreeIndex) * static_cast<double>(2U * secondIndex + 1U) * angleStep;
                rowSum += samples[secondIndex] * compileTimeCosine(angle);
            }
            const double rawCoefficient = scale * rowSum;
            chebyshevRow[degreeIndex] = (degreeIndex == 0U) ? (0.5 * rawCoefficient) : rawCoefficient;
        }
        secondMonomialRows[firstIndex] = convertChebyshevToMonomial<3U>(chebyshevRow);
    }

    BicubicChebyshevTile tile{};
    for (std::size_t secondPower = 0U; secondPower < nodeCount; ++secondPower) {
        std::array<double, nodeCount> chebyshevColumn{};
        for (std::size_t degreeIndex = 0U; degreeIndex < nodeCount; ++degreeIndex) {
            double columnSum = 0.0;
            for (std::size_t firstIndex = 0U; firstIndex < nodeCount; ++firstIndex) {
                const double angle =
                    static_cast<double>(degreeIndex) * static_cast<double>(2U * firstIndex + 1U) * angleStep;
                columnSum += secondMonomialRows[firstIndex][secondPower] * compileTimeCosine(angle);
            }
            const double rawCoefficient = scale * columnSum;
            chebyshevColumn[degreeIndex] = (degreeIndex == 0U) ? (0.5 * rawCoefficient) : rawCoefficient;
        }
        const auto monomialColumn = convertChebyshevToMonomial<3U>(chebyshevColumn);
        for (std::size_t firstPower = 0U; firstPower < nodeCount; ++firstPower) {
            tile.monomialCoefficients[firstPower][secondPower] = static_cast<float>(monomialColumn[firstPower]);
        }
    }
    return tile;
}

template <std::size_t FirstTileCount, std::size_t SecondTileCount, typename FunctionType>
[[nodiscard]] consteval TiledBicubicChebyshevTensor<FirstTileCount, SecondTileCount> buildTiledBicubicChebyshevTensor(
    double firstLowerBound, double firstUpperBound, double secondLowerBound, double secondUpperBound,
    FunctionType&& function) noexcept {
    const double firstWidth = (firstUpperBound - firstLowerBound) / static_cast<double>(FirstTileCount);
    const double secondWidth = (secondUpperBound - secondLowerBound) / static_cast<double>(SecondTileCount);
    TiledBicubicChebyshevTensor<FirstTileCount, SecondTileCount> tensor{
        .tiles = {},
        .firstLowerBound = firstLowerBound,
        .firstUpperBound = firstUpperBound,
        .firstInverseTileWidth = static_cast<double>(FirstTileCount) / (firstUpperBound - firstLowerBound),
        .secondLowerBound = secondLowerBound,
        .secondUpperBound = secondUpperBound,
        .secondInverseTileWidth = static_cast<double>(SecondTileCount) / (secondUpperBound - secondLowerBound),
    };
    for (std::size_t firstTile = 0U; firstTile < FirstTileCount; ++firstTile) {
        const double tileFirstLower = firstLowerBound + static_cast<double>(firstTile) * firstWidth;
        const double tileFirstUpper =
            (firstTile + 1U == FirstTileCount) ? firstUpperBound : (tileFirstLower + firstWidth);
        for (std::size_t secondTile = 0U; secondTile < SecondTileCount; ++secondTile) {
            const double tileSecondLower = secondLowerBound + static_cast<double>(secondTile) * secondWidth;
            const double tileSecondUpper =
                (secondTile + 1U == SecondTileCount) ? secondUpperBound : (tileSecondLower + secondWidth);
            tensor.tiles[firstTile][secondTile] =
                buildBicubicChebyshevTile(tileFirstLower, tileFirstUpper, tileSecondLower, tileSecondUpper, function);
        }
    }
    return tensor;
}

// Evaluates a single 64-byte bicubic tile in 15 float32 FMAs (4 parallel Estrin latency levels = ~12 cycles).
template <std::size_t FirstTileCount, std::size_t SecondTileCount>
[[nodiscard]] inline double evaluateTiledBicubicChebyshevTensor(
    const TiledBicubicChebyshevTensor<FirstTileCount, SecondTileCount>& tensor, double firstValue,
    double secondValue) noexcept {
    const double firstClamped = clampToDomainNotANumberSafe(firstValue, tensor.firstLowerBound, tensor.firstUpperBound);
    const double secondClamped =
        clampToDomainNotANumberSafe(secondValue, tensor.secondLowerBound, tensor.secondUpperBound);
    const double firstScaled =
        clampToDomainNotANumberSafe((firstClamped - tensor.firstLowerBound) * tensor.firstInverseTileWidth, 0.0,
                                    static_cast<double>(FirstTileCount));
    const double secondScaled =
        clampToDomainNotANumberSafe((secondClamped - tensor.secondLowerBound) * tensor.secondInverseTileWidth, 0.0,
                                    static_cast<double>(SecondTileCount));
    const std::size_t firstIndex = std::min<std::size_t>(static_cast<std::size_t>(firstScaled), FirstTileCount - 1U);
    const std::size_t secondIndex = std::min<std::size_t>(static_cast<std::size_t>(secondScaled), SecondTileCount - 1U);
    const float firstCoordinate =
        static_cast<float>(std::fma(2.0, firstScaled - static_cast<double>(firstIndex), -1.0));
    const float secondCoordinate =
        static_cast<float>(std::fma(2.0, secondScaled - static_cast<double>(secondIndex), -1.0));
    const float firstSquared = firstCoordinate * firstCoordinate;
    const float secondSquared = secondCoordinate * secondCoordinate;

    const auto& coefficients = tensor.tiles[firstIndex][secondIndex].monomialCoefficients;
    const float rowZero =
        std::fma(secondSquared, std::fma(secondCoordinate, coefficients[0U][3U], coefficients[0U][2U]),
                 std::fma(secondCoordinate, coefficients[0U][1U], coefficients[0U][0U]));
    const float rowOne = std::fma(secondSquared, std::fma(secondCoordinate, coefficients[1U][3U], coefficients[1U][2U]),
                                  std::fma(secondCoordinate, coefficients[1U][1U], coefficients[1U][0U]));
    const float rowTwo = std::fma(secondSquared, std::fma(secondCoordinate, coefficients[2U][3U], coefficients[2U][2U]),
                                  std::fma(secondCoordinate, coefficients[2U][1U], coefficients[2U][0U]));
    const float rowThree =
        std::fma(secondSquared, std::fma(secondCoordinate, coefficients[3U][3U], coefficients[3U][2U]),
                 std::fma(secondCoordinate, coefficients[3U][1U], coefficients[3U][0U]));

    return static_cast<double>(std::fma(firstSquared, std::fma(firstCoordinate, rowThree, rowTwo),
                                        std::fma(firstCoordinate, rowOne, rowZero)));
}

} // namespace derivean::simulation::thermodynamics
