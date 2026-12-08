// Cohesive SCVT mantle diffusion spectral bound (Gershgorin 1931; Lanczos 1950), conservative q-form
// stencil builder (Droniou 2014), and 1D Chebyshev matrix-exponential coefficient schedule
// (Tal-Ezer & Kosloff 1984; Bergamaschi & Vianello 2000; Abramowitz & Stegun 1964) (513 lines).
#include "planet/mantle/fn/PlanetMantleDiffusionSchedule.hpp"

#include "math/fn/DeterministicHash.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::render::simulation {

namespace {

constexpr double kChebyshevTruncationTolerance = 1.0e-6;
constexpr double kGershgorinRoundingSafetyFactor = 1.002;
constexpr double kLanczosSafetyMarginFactor = 1.03;
constexpr std::size_t kLanczosIterationCount = 32U;

// Counts how many eigenvalues of a symmetric tridiagonal matrix (diagonal, subdiagonal) are strictly greater than shift.
std::size_t countTridiagonalEigenvaluesAbove(
    const std::vector<double>& diagonalEntries,
    const std::vector<double>& subdiagonalEntries,
    double shiftValue
) noexcept {
    const std::size_t dimension = diagonalEntries.size();
    std::size_t countAbove = 0U;
    double previousRatio = 1.0;
    for (std::size_t rowIndex = 0U; rowIndex < dimension; ++rowIndex) {
        double ratio = diagonalEntries[rowIndex] - shiftValue;
        if (rowIndex > 0U) {
            const double offDiagonal = subdiagonalEntries[rowIndex - 1U];
            const double safeDenominator = (std::abs(previousRatio) < 1.0e-300)
                ? ((previousRatio < 0.0) ? -1.0e-300 : 1.0e-300)
                : previousRatio;
            ratio -= (offDiagonal * offDiagonal) / safeDenominator;
        }
        if (ratio > 0.0) {
            ++countAbove;
        }
        previousRatio = ratio;
    }
    return countAbove;
}

double computeLargestTridiagonalEigenvalue(
    const std::vector<double>& diagonalEntries,
    const std::vector<double>& subdiagonalEntries,
    double upperBoundEstimate
) noexcept {
    if (diagonalEntries.empty()) {
        return 0.0;
    }
    double lowerBound = 0.0;
    double upperBound = std::max(upperBoundEstimate, diagonalEntries[0]);
    for (std::size_t rowIndex = 0U; rowIndex < diagonalEntries.size(); ++rowIndex) {
        const double leftOffDiagonal = (rowIndex > 0U) ? std::abs(subdiagonalEntries[rowIndex - 1U]) : 0.0;
        const double rightOffDiagonal = (rowIndex + 1U < diagonalEntries.size()) ? std::abs(subdiagonalEntries[rowIndex]) : 0.0;
        upperBound = std::max(upperBound, diagonalEntries[rowIndex] + leftOffDiagonal + rightOffDiagonal);
    }
    for (int bisectionIndex = 0; bisectionIndex < 48; ++bisectionIndex) {
        const double midpoint = 0.5 * (lowerBound + upperBound);
        if (countTridiagonalEigenvaluesAbove(diagonalEntries, subdiagonalEntries, midpoint) > 0U) {
            lowerBound = midpoint;
        } else {
            upperBound = midpoint;
        }
    }
    return upperBound;
}

// Computes truncated Chebyshev series weights c_k = 2 * exp(-alpha) * I_k(alpha) (for k >= 1)
// for exp(-z) on z in [0, 2 * alpha] using Miller's backward recurrence (Abramowitz & Stegun 1964 §9.12;
// Tal-Ezer & Kosloff 1984; Bergamaschi & Vianello 2000).
std::vector<double> computeExponentialChebyshevCoefficients(
    double halfSpectralProduct,
    double truncationTolerance
) {
    if (!(halfSpectralProduct > 0.0) || !std::isfinite(halfSpectralProduct)) {
        return {};
    }
    const double effectiveTolerance = std::max(truncationTolerance, 1.0e-12);
    const std::size_t estimatedMaximumDegree = static_cast<std::size_t>(
        std::ceil(5.0 * std::sqrt(halfSpectralProduct) + 28.0)
    );
    const std::size_t recurrenceStartIndex =
        estimatedMaximumDegree +
        static_cast<std::size_t>(std::ceil(4.0 * std::sqrt(halfSpectralProduct + 1.0))) +
        44U;

    std::vector<double> besselValues(recurrenceStartIndex + 2U, 0.0);
    besselValues[recurrenceStartIndex] = 1.0;
    for (std::size_t orderIndex = recurrenceStartIndex; orderIndex > 0U; --orderIndex) {
        const double previousValue =
            (2.0 * static_cast<double>(orderIndex) / halfSpectralProduct) * besselValues[orderIndex] +
            besselValues[orderIndex + 1U];
        besselValues[orderIndex - 1U] = previousValue;
        if (previousValue > 1.0e100) {
            constexpr double kRescaleFactor = 1.0e-100;
            for (std::size_t rescaleIndex = orderIndex - 1U; rescaleIndex <= recurrenceStartIndex; ++rescaleIndex) {
                besselValues[rescaleIndex] *= kRescaleFactor;
            }
        }
    }

    double normalizationSum = besselValues[0];
    for (std::size_t orderIndex = 1U; orderIndex <= recurrenceStartIndex; ++orderIndex) {
        normalizationSum += 2.0 * besselValues[orderIndex];
    }
    if (!(normalizationSum > 0.0) || !std::isfinite(normalizationSum)) {
        return {};
    }

    const double inverseNormalization = 1.0 / normalizationSum;
    double accumulatedTail = 0.0;
    std::size_t retainedDegree = 0U;
    for (std::size_t orderIndex = estimatedMaximumDegree; orderIndex > 0U; --orderIndex) {
        const double stageWeight = 2.0 * besselValues[orderIndex] * inverseNormalization;
        accumulatedTail += stageWeight;
        if (accumulatedTail > effectiveTolerance) {
            retainedDegree = orderIndex;
            break;
        }
    }

    std::vector<double> coefficients(retainedDegree + 1U, 0.0);
    for (std::size_t orderIndex = 1U; orderIndex <= retainedDegree; ++orderIndex) {
        coefficients[orderIndex] = 2.0 * besselValues[orderIndex] * inverseNormalization;
    }
    return coefficients;
}

// Evaluates the exact coupled 2-layer broad-inhibition transfer function
//   h(lambda) = mu * (exp(-z_u) - exp(-(z_b + mu))) / ((z_b + mu) - z_u)
// without cancellation or overflow across arbitrary (kappa_u, kappa_b, mu).
double evaluateBroadFromUpperTransferFunction(
    double upperDimensionlessEigenvalue,
    double broadDimensionlessEigenvalue,
    double relaxationArgument
) noexcept {
    const double eigenvalueDifference = (broadDimensionlessEigenvalue + relaxationArgument) - upperDimensionlessEigenvalue;
    if (std::abs(eigenvalueDifference) < 1.0e-5) {
        const double phiOneSeries =
            1.0 - eigenvalueDifference * (0.5 - eigenvalueDifference * (1.0 / 6.0 - eigenvalueDifference / 24.0));
        return relaxationArgument * std::exp(-upperDimensionlessEigenvalue) * phiOneSeries;
    }
    if (eigenvalueDifference > 0.0) {
        return relaxationArgument * std::exp(-upperDimensionlessEigenvalue) *
               (-std::expm1(-eigenvalueDifference)) / eigenvalueDifference;
    }
    return relaxationArgument * std::exp(-(broadDimensionlessEigenvalue + relaxationArgument)) *
           (-std::expm1(eigenvalueDifference)) / (-eigenvalueDifference);
}

// Computes Chebyshev expansion weights d_k (k >= 1) of h(lambda) on [0, spectralBound] via
// Chebyshev-Lobatto quadrature so coupled broad relaxation + lateral diffusion is semigroup-exact.
std::vector<double> computeBroadFromUpperChebyshevCoefficients(
    double spectralBoundPerSquareMeter,
    double stepDeltaSeconds,
    double upperDiffusivitySquareMetersPerSecond,
    double broadDiffusivitySquareMetersPerSecond,
    double broadInhibitionLengthMeters,
    std::size_t maximumSearchDegree,
    double truncationTolerance
) {
    if (!(spectralBoundPerSquareMeter > 0.0) || !(stepDeltaSeconds > 0.0) ||
        !(broadDiffusivitySquareMetersPerSecond > 0.0) || !(broadInhibitionLengthMeters > 0.0) ||
        maximumSearchDegree == 0U) {
        return {};
    }
    const double relaxationArgument =
        (broadDiffusivitySquareMetersPerSecond * stepDeltaSeconds) /
        (broadInhibitionLengthMeters * broadInhibitionLengthMeters);
    if (!(relaxationArgument > 0.0)) {
        return {};
    }

    const std::size_t quadratureIntervalCount = std::max<std::size_t>(128U, 2U * maximumSearchDegree);
    std::vector<double> nodeCosines(quadratureIntervalCount + 1U, 0.0);
    std::vector<double> nodeTransferValues(quadratureIntervalCount + 1U, 0.0);
    const double inverseIntervalCount = 1.0 / static_cast<double>(quadratureIntervalCount);
    for (std::size_t nodeIndex = 0U; nodeIndex <= quadratureIntervalCount; ++nodeIndex) {
        const double cosineValue = std::cos(std::numbers::pi * static_cast<double>(nodeIndex) * inverseIntervalCount);
        nodeCosines[nodeIndex] = cosineValue;
        const double eigenvaluePerSquareMeter = 0.5 * spectralBoundPerSquareMeter * (1.0 - cosineValue);
        const double upperDimensionless = upperDiffusivitySquareMetersPerSecond * eigenvaluePerSquareMeter * stepDeltaSeconds;
        const double broadDimensionless = broadDiffusivitySquareMetersPerSecond * eigenvaluePerSquareMeter * stepDeltaSeconds;
        nodeTransferValues[nodeIndex] =
            evaluateBroadFromUpperTransferFunction(upperDimensionless, broadDimensionless, relaxationArgument);
    }

    auto computeLobattoInnerProduct = [&](const std::vector<double>& polynomialValues) -> double {
        double sum = 0.5 * nodeTransferValues[0] * polynomialValues[0] +
                     0.5 * nodeTransferValues[quadratureIntervalCount] * polynomialValues[quadratureIntervalCount];
        for (std::size_t nodeIndex = 1U; nodeIndex < quadratureIntervalCount; ++nodeIndex) {
            sum += nodeTransferValues[nodeIndex] * polynomialValues[nodeIndex];
        }
        return sum;
    };

    std::vector<double> previousPolynomial(quadratureIntervalCount + 1U, 1.0);
    std::vector<double> currentPolynomial = nodeCosines;
    std::vector<double> nextPolynomial(quadratureIntervalCount + 1U, 0.0);
    std::vector<double> rawCoefficients(maximumSearchDegree + 1U, 0.0);
    rawCoefficients[1] = 2.0 * inverseIntervalCount * computeLobattoInnerProduct(currentPolynomial);
    for (std::size_t orderIndex = 2U; orderIndex <= maximumSearchDegree; ++orderIndex) {
        for (std::size_t nodeIndex = 0U; nodeIndex <= quadratureIntervalCount; ++nodeIndex) {
            nextPolynomial[nodeIndex] =
                2.0 * nodeCosines[nodeIndex] * currentPolynomial[nodeIndex] - previousPolynomial[nodeIndex];
        }
        rawCoefficients[orderIndex] = 2.0 * inverseIntervalCount * computeLobattoInnerProduct(nextPolynomial);
        previousPolynomial.swap(currentPolynomial);
        currentPolynomial.swap(nextPolynomial);
    }

    double accumulatedTail = 0.0;
    std::size_t retainedDegree = 0U;
    for (std::size_t orderIndex = maximumSearchDegree; orderIndex > 0U; --orderIndex) {
        accumulatedTail += std::abs(rawCoefficients[orderIndex]);
        if (accumulatedTail > truncationTolerance) {
            retainedDegree = orderIndex;
            break;
        }
    }
    rawCoefficients.resize(retainedDegree + 1U);
    rawCoefficients[0] = 0.0;
    return rawCoefficients;
}

} // namespace

double computePlanetLaplacianSpectralBoundPerSquareMeter(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid
) noexcept {
    const std::uint32_t cellCount = planetGrid.totalCellCount;
    if (cellCount == 0U || planetGrid.cellAreasSquareMeters.size() < cellCount) {
        return 0.0;
    }

    std::vector<double> cellDiagonalConductanceSums(cellCount, 0.0);
    for (const auto& edge : planetGrid.edges) {
        const double edgeConductance = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
        if (edge.firstCellIndex < cellCount) {
            cellDiagonalConductanceSums[edge.firstCellIndex] += edgeConductance;
        }
        if (edge.secondCellIndex < cellCount) {
            cellDiagonalConductanceSums[edge.secondCellIndex] += edgeConductance;
        }
    }
    double maximumDiagonalEntryPerSquareMeter = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumDiagonalEntryPerSquareMeter = std::max(
            maximumDiagonalEntryPerSquareMeter,
            cellDiagonalConductanceSums[cellIndex] * planetGrid.cellInverseAreasPerSquareMeter[cellIndex]
        );
    }
    // Rigorous Gershgorin upper bound on M^-1 K (Gershgorin 1931).
    const double gershgorinUpperBound =
        2.0 * maximumDiagonalEntryPerSquareMeter * kGershgorinRoundingSafetyFactor;
    if (cellCount < 8U || gershgorinUpperBound <= 0.0) {
        return gershgorinUpperBound;
    }

    // Refine via 32-step symmetric Lanczos tridiagonalization on M^(-1/2) K M^(-1/2) (Lanczos 1950)
    // to tighten the hexagonal SCVT spectral bound by ~30-35% while retaining a 3% safety margin.
    std::vector<double> inverseSquareRootArea(cellCount, 0.0);
    std::vector<double> currentVector(cellCount, 0.0);
    std::vector<double> previousVector(cellCount, 0.0);
    std::vector<double> productVector(cellCount, 0.0);
    double initialNormSquared = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        inverseSquareRootArea[cellIndex] = std::sqrt(planetGrid.cellInverseAreasPerSquareMeter[cellIndex]);
        const double sampleValue =
            derivean::simulation::math::sampleDeterministicSignedUnit(0x4C616E637A6F73ULL, cellIndex + 1ULL);
        currentVector[cellIndex] = sampleValue;
        initialNormSquared += sampleValue * sampleValue;
    }
    if (initialNormSquared <= 1.0e-30) {
        return gershgorinUpperBound;
    }
    const double inverseInitialNorm = 1.0 / std::sqrt(initialNormSquared);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        currentVector[cellIndex] *= inverseInitialNorm;
    }

    std::vector<double> tridiagonalDiagonal;
    std::vector<double> tridiagonalSubdiagonal;
    tridiagonalDiagonal.reserve(kLanczosIterationCount);
    tridiagonalSubdiagonal.reserve(kLanczosIterationCount);
    double previousBeta = 0.0;

    for (std::size_t iterationIndex = 0U; iterationIndex < kLanczosIterationCount; ++iterationIndex) {
        std::fill(productVector.begin(), productVector.end(), 0.0);
        for (const auto& edge : planetGrid.edges) {
            const double edgeConductance = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            const double firstScaled = currentVector[edge.firstCellIndex] * inverseSquareRootArea[edge.firstCellIndex];
            const double secondScaled = currentVector[edge.secondCellIndex] * inverseSquareRootArea[edge.secondCellIndex];
            const double flux = edgeConductance * (firstScaled - secondScaled);
            productVector[edge.firstCellIndex] += flux * inverseSquareRootArea[edge.firstCellIndex];
            productVector[edge.secondCellIndex] -= flux * inverseSquareRootArea[edge.secondCellIndex];
        }

        double alphaValue = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            alphaValue += currentVector[cellIndex] * productVector[cellIndex];
        }
        tridiagonalDiagonal.push_back(alphaValue);

        double residualNormSquared = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double residualValue =
                productVector[cellIndex] - alphaValue * currentVector[cellIndex] - previousBeta * previousVector[cellIndex];
            productVector[cellIndex] = residualValue;
            residualNormSquared += residualValue * residualValue;
        }
        const double nextBeta = std::sqrt(residualNormSquared);
        if (nextBeta <= 1.0e-14 * gershgorinUpperBound) {
            break;
        }
        tridiagonalSubdiagonal.push_back(nextBeta);
        const double inverseNextBeta = 1.0 / nextBeta;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            previousVector[cellIndex] = currentVector[cellIndex];
            currentVector[cellIndex] = productVector[cellIndex] * inverseNextBeta;
        }
        previousBeta = nextBeta;
    }

    const double lanczosLargestEigenvalue =
        computeLargestTridiagonalEigenvalue(tridiagonalDiagonal, tridiagonalSubdiagonal, gershgorinUpperBound);
    if (!(lanczosLargestEigenvalue > 0.0) || !std::isfinite(lanczosLargestEigenvalue)) {
        return gershgorinUpperBound;
    }
    return std::min(lanczosLargestEigenvalue * kLanczosSafetyMarginFactor, gershgorinUpperBound);
}

std::vector<PlanetMantleDiffusionStencil> buildPlanetMantleDiffusionStencils(
    const derivean::simulation::sphere::VoronoiSphereGrid& planetGrid,
    double spectralBoundPerSquareMeter
) {
    const std::uint32_t cellCount = planetGrid.totalCellCount;
    std::vector<PlanetMantleDiffusionStencil> stencils(cellCount);
    if (cellCount == 0U || !(spectralBoundPerSquareMeter > 0.0) || !(planetGrid.totalSurfaceAreaSquareMeters > 0.0)) {
        return stencils;
    }

    const double meanCellAreaSquareMeters =
        planetGrid.totalSurfaceAreaSquareMeters / static_cast<double>(cellCount);
    const double edgeNormalizationScale = 2.0 / (spectralBoundPerSquareMeter * meanCellAreaSquareMeters);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        PlanetMantleDiffusionStencil& stencil = stencils[cellIndex];
        const std::uint32_t incidentEdgeCount =
            std::min<std::uint32_t>(static_cast<std::uint32_t>(planetGrid.cellPolygonVertexCounts[cellIndex]), 6U);
        std::uint32_t neighborIndices[6]{cellIndex, cellIndex, cellIndex, cellIndex, cellIndex, cellIndex};
        float normalizedWeights[6]{0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        std::uint32_t firstCellSignMask = 0U;

        for (std::uint32_t slotIndex = 0U; slotIndex < incidentEdgeCount; ++slotIndex) {
            const std::uint32_t edgeIndex = planetGrid.cellIncidentEdgeIndices[cellIndex][slotIndex];
            const auto& edge = planetGrid.edges[edgeIndex];
            const bool isCurrentCellFirst = (edge.firstCellIndex == cellIndex);
            neighborIndices[slotIndex] = isCurrentCellFirst ? edge.secondCellIndex : edge.firstCellIndex;
            const double edgeConductance = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            normalizedWeights[slotIndex] = static_cast<float>(edgeConductance * edgeNormalizationScale);
            if (isCurrentCellFirst) {
                firstCellSignMask |= (1U << slotIndex);
            }
        }

        const double exactRelativeInverseArea =
            meanCellAreaSquareMeters * planetGrid.cellInverseAreasPerSquareMeter[cellIndex];
        const float relativeInverseAreaHigh = static_cast<float>(exactRelativeInverseArea);
        const float relativeInverseAreaLow =
            static_cast<float>(exactRelativeInverseArea - static_cast<double>(relativeInverseAreaHigh));

        stencil.neighborCellIndicesLow = glm::uvec4{
            neighborIndices[0], neighborIndices[1], neighborIndices[2], neighborIndices[3]
        };
        stencil.neighborCellIndicesHighAndMetadata = glm::uvec4{
            neighborIndices[4], neighborIndices[5], incidentEdgeCount, firstCellSignMask
        };
        stencil.normalizedEdgeWeightsLow = glm::vec4{
            normalizedWeights[0], normalizedWeights[1], normalizedWeights[2], normalizedWeights[3]
        };
        stencil.normalizedEdgeWeightsHighAndRelativeInverseArea = glm::vec4{
            normalizedWeights[4], normalizedWeights[5], relativeInverseAreaHigh, relativeInverseAreaLow
        };
    }
    return stencils;
}

void updatePlanetMantleDiffusionChebyshevCache(
    PlanetMantleDiffusionChebyshevCache& cache,
    double stepDeltaSeconds,
    double upperDiffusivitySquareMetersPerSecond,
    double lowerDiffusivitySquareMetersPerSecond,
    double broadDiffusivitySquareMetersPerSecond,
    double broadInhibitionLengthMeters,
    double spectralBoundPerSquareMeter
) {
    const double clampedUpperDiffusivity = std::max(upperDiffusivitySquareMetersPerSecond, 0.0);
    const double clampedLowerDiffusivity = std::max(lowerDiffusivitySquareMetersPerSecond, 0.0);
    const double clampedBroadDiffusivity = std::max(broadDiffusivitySquareMetersPerSecond, 0.0);
    const double clampedBroadLength = std::max(broadInhibitionLengthMeters, 0.0);

    if (cache.isValid &&
        cache.cachedStepDeltaSeconds == stepDeltaSeconds &&
        cache.cachedUpperDiffusivitySquareMetersPerSecond == clampedUpperDiffusivity &&
        cache.cachedLowerDiffusivitySquareMetersPerSecond == clampedLowerDiffusivity &&
        cache.cachedBroadDiffusivitySquareMetersPerSecond == clampedBroadDiffusivity &&
        cache.cachedBroadInhibitionLengthMeters == clampedBroadLength &&
        cache.cachedSpectralBoundPerSquareMeter == spectralBoundPerSquareMeter) {
        return;
    }

    cache.isValid = true;
    cache.cachedStepDeltaSeconds = stepDeltaSeconds;
    cache.cachedUpperDiffusivitySquareMetersPerSecond = clampedUpperDiffusivity;
    cache.cachedLowerDiffusivitySquareMetersPerSecond = clampedLowerDiffusivity;
    cache.cachedBroadDiffusivitySquareMetersPerSecond = clampedBroadDiffusivity;
    cache.cachedBroadInhibitionLengthMeters = clampedBroadLength;
    cache.cachedSpectralBoundPerSquareMeter = spectralBoundPerSquareMeter;

    const double broadRelaxationArgument =
        (clampedBroadDiffusivity > 0.0 && clampedBroadLength > 0.0 && stepDeltaSeconds > 0.0)
            ? ((clampedBroadDiffusivity * stepDeltaSeconds) / (clampedBroadLength * clampedBroadLength))
            : 0.0;
    const double broadDecayFactor = std::exp(-broadRelaxationArgument);
    cache.broadRelaxationFactor = (broadRelaxationArgument > 0.0) ? (-std::expm1(-broadRelaxationArgument)) : 0.0;

    const double upperHalfSpectralProduct = 0.5 * clampedUpperDiffusivity * spectralBoundPerSquareMeter * stepDeltaSeconds;
    const double lowerHalfSpectralProduct = 0.5 * clampedLowerDiffusivity * spectralBoundPerSquareMeter * stepDeltaSeconds;
    const double broadHalfSpectralProduct = 0.5 * clampedBroadDiffusivity * spectralBoundPerSquareMeter * stepDeltaSeconds;

    const std::vector<double> upperCoefficients =
        computeExponentialChebyshevCoefficients(upperHalfSpectralProduct, kChebyshevTruncationTolerance);
    const std::vector<double> lowerCoefficients =
        computeExponentialChebyshevCoefficients(lowerHalfSpectralProduct, kChebyshevTruncationTolerance);
    const double broadHomogeneousTolerance =
        (broadDecayFactor > 1.0e-12) ? (kChebyshevTruncationTolerance / broadDecayFactor) : 1.0;
    std::vector<double> broadCoefficients =
        (broadDecayFactor > 1.0e-12)
            ? computeExponentialChebyshevCoefficients(broadHalfSpectralProduct, broadHomogeneousTolerance)
            : std::vector<double>{};
    for (double& coefficient : broadCoefficients) {
        coefficient *= broadDecayFactor;
    }

    const std::size_t broadTransferSearchDegree = std::max<std::size_t>(
        {
            upperCoefficients.size(),
            broadCoefficients.size(),
            static_cast<std::size_t>(std::ceil(5.0 * std::sqrt(std::max(broadHalfSpectralProduct, upperHalfSpectralProduct)) + 28.0)),
            16U,
        }
    );
    const std::vector<double> broadFromUpperCoefficients = computeBroadFromUpperChebyshevCoefficients(
        spectralBoundPerSquareMeter,
        stepDeltaSeconds,
        clampedUpperDiffusivity,
        clampedBroadDiffusivity,
        clampedBroadLength,
        broadTransferSearchDegree,
        kChebyshevTruncationTolerance
    );

    const std::size_t upperDegree = upperCoefficients.empty() ? 0U : (upperCoefficients.size() - 1U);
    const std::size_t lowerDegree = lowerCoefficients.empty() ? 0U : (lowerCoefficients.size() - 1U);
    const std::size_t broadDegree = broadCoefficients.empty() ? 0U : (broadCoefficients.size() - 1U);
    const std::size_t broadFromUpperDegree =
        broadFromUpperCoefficients.empty() ? 0U : (broadFromUpperCoefficients.size() - 1U);
    const std::size_t upperRecurrenceDegree = std::max(upperDegree, broadFromUpperDegree);
    const std::size_t maximumDegree = std::max({upperRecurrenceDegree, lowerDegree, broadDegree});

    cache.maximumStageDegree = static_cast<std::uint32_t>(maximumDegree);
    cache.upperStageCoefficients.assign(maximumDegree + 1U, 0.0f);
    cache.lowerStageCoefficients.assign(maximumDegree + 1U, 0.0f);
    cache.broadStageCoefficients.assign(maximumDegree + 1U, 0.0f);
    cache.broadFromUpperStageCoefficients.assign(maximumDegree + 1U, 0.0f);
    cache.stageActiveChannelMasks.assign(maximumDegree + 1U, 0U);

    for (std::size_t stageIndex = 1U; stageIndex <= maximumDegree; ++stageIndex) {
        if (stageIndex <= upperDegree) {
            cache.upperStageCoefficients[stageIndex] = static_cast<float>(upperCoefficients[stageIndex]);
        }
        if (stageIndex <= lowerDegree) {
            cache.lowerStageCoefficients[stageIndex] = static_cast<float>(lowerCoefficients[stageIndex]);
        }
        if (stageIndex <= broadDegree) {
            cache.broadStageCoefficients[stageIndex] = static_cast<float>(broadCoefficients[stageIndex]);
        }
        if (stageIndex <= broadFromUpperDegree) {
            cache.broadFromUpperStageCoefficients[stageIndex] = static_cast<float>(broadFromUpperCoefficients[stageIndex]);
        }
        std::uint32_t activeMask = 0U;
        if (stageIndex <= upperRecurrenceDegree) {
            activeMask |= 1U;
        }
        if (stageIndex <= lowerDegree) {
            activeMask |= 2U;
        }
        if (stageIndex <= broadDegree) {
            activeMask |= 4U;
        }
        cache.stageActiveChannelMasks[stageIndex] = activeMask;
    }
}

} // namespace derivean::render::simulation
