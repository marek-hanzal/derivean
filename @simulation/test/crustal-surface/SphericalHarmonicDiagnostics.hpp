#pragma once

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::test {

inline constexpr std::size_t maximumDiagnosticHarmonicDegree = 10U;

struct SphericalHarmonicSpectrum {
    std::array<double, maximumDiagnosticHarmonicDegree + 1U> powerByDegree{};
    double longWavelengthPowerOneToFour = 0.0;
    double shortWavelengthPowerSixToTen = 0.0;
    double longToShortPowerRatio = 0.0;
    double totalVariancePower = 0.0;
};

// Computes exact orthonormal real spherical-harmonic power P(l) = sum_{m=-l..l} c_{lm}^2 for degrees l = 0..10
// using solid-angle quadrature on the Voronoi sphere. Rotationally invariant under arbitrary 3D sphere rotations.
template <typename ScalarType>
[[nodiscard]] SphericalHarmonicSpectrum computeSphericalHarmonicPowerSpectrum(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const ScalarType> fieldValues) noexcept {
    constexpr std::size_t maximumDegree = maximumDiagnosticHarmonicDegree;
    constexpr std::size_t degreeCount = maximumDegree + 1U;
    std::array<std::array<double, degreeCount>, degreeCount> cosineCoefficients{};
    std::array<std::array<double, degreeCount>, degreeCount> sineCoefficients{};

    std::array<std::array<double, degreeCount>, degreeCount> normalization{};
    constexpr double inverseFourPi = 1.0 / (4.0 * std::numbers::pi);
    for (std::size_t degree = 0U; degree <= maximumDegree; ++degree) {
        double factorialRatio = 1.0;
        for (std::size_t order = 0U; order <= degree; ++order) {
            if (order > 0U) {
                factorialRatio /= static_cast<double>(degree + order) * static_cast<double>(degree - order + 1U);
            }
            const double weight =
                (order == 0U ? 1.0 : 2.0) * static_cast<double>(2U * degree + 1U) * inverseFourPi * factorialRatio;
            normalization[degree][order] = std::sqrt(weight);
        }
    }

    const std::size_t cellCount = std::min<std::size_t>(grid.totalCellCount, fieldValues.size());
    double weightedFieldSum = 0.0;
    double solidAngleSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        weightedFieldSum += solidAngle * static_cast<double>(fieldValues[cellIndex]);
        solidAngleSum += solidAngle;
    }
    const double fieldMean = solidAngleSum > 0.0 ? (weightedFieldSum / solidAngleSum) : 0.0;

    SphericalHarmonicSpectrum spectrum{};
    std::array<std::array<double, degreeCount>, degreeCount> legendre{};
    std::array<double, degreeCount> cosineOrder{};
    std::array<double, degreeCount> sineOrder{};

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        const double centeredValue = static_cast<double>(fieldValues[cellIndex]) - fieldMean;
        const double weightedValue = solidAngle * centeredValue;
        spectrum.totalVariancePower += solidAngle * centeredValue * centeredValue;

        const auto& direction = grid.cellDirections[cellIndex];
        const double cosineTheta = std::clamp(direction.coordinateZ, -1.0, 1.0);
        const double sineTheta = std::sqrt(std::max(0.0, 1.0 - cosineTheta * cosineTheta));
        const double horizontalRadius = std::hypot(direction.coordinateX, direction.coordinateY);
        const double cosinePhi = horizontalRadius > 1.0e-15 ? (direction.coordinateX / horizontalRadius) : 1.0;
        const double sinePhi = horizontalRadius > 1.0e-15 ? (direction.coordinateY / horizontalRadius) : 0.0;

        cosineOrder[0] = 1.0;
        sineOrder[0] = 0.0;
        for (std::size_t order = 1U; order <= maximumDegree; ++order) {
            cosineOrder[order] = cosineOrder[order - 1U] * cosinePhi - sineOrder[order - 1U] * sinePhi;
            sineOrder[order] = sineOrder[order - 1U] * cosinePhi + cosineOrder[order - 1U] * sinePhi;
        }

        // Standard Condon-Shortley-free associated Legendre recurrence P_l^m(cos theta).
        legendre[0][0] = 1.0;
        for (std::size_t order = 1U; order <= maximumDegree; ++order) {
            legendre[order][order] =
                static_cast<double>(2U * order - 1U) * sineTheta * legendre[order - 1U][order - 1U];
        }
        for (std::size_t order = 0U; order < maximumDegree; ++order) {
            legendre[order + 1U][order] = static_cast<double>(2U * order + 1U) * cosineTheta * legendre[order][order];
        }
        for (std::size_t order = 0U; order <= maximumDegree; ++order) {
            for (std::size_t degree = order + 2U; degree <= maximumDegree; ++degree) {
                legendre[degree][order] =
                    (static_cast<double>(2U * degree - 1U) * cosineTheta * legendre[degree - 1U][order] -
                     static_cast<double>(degree + order - 1U) * legendre[degree - 2U][order]) /
                    static_cast<double>(degree - order);
            }
        }

        for (std::size_t degree = 0U; degree <= maximumDegree; ++degree) {
            cosineCoefficients[degree][0] += weightedValue * normalization[degree][0] * legendre[degree][0];
            for (std::size_t order = 1U; order <= degree; ++order) {
                const double scaledBasis = weightedValue * normalization[degree][order] * legendre[degree][order];
                cosineCoefficients[degree][order] += scaledBasis * cosineOrder[order];
                sineCoefficients[degree][order] += scaledBasis * sineOrder[order];
            }
        }
    }

    for (std::size_t degree = 0U; degree <= maximumDegree; ++degree) {
        double degreePower = cosineCoefficients[degree][0] * cosineCoefficients[degree][0];
        for (std::size_t order = 1U; order <= degree; ++order) {
            degreePower += cosineCoefficients[degree][order] * cosineCoefficients[degree][order] +
                           sineCoefficients[degree][order] * sineCoefficients[degree][order];
        }
        spectrum.powerByDegree[degree] = degreePower;
    }

    for (std::size_t degree = 1U; degree <= 4U; ++degree) {
        spectrum.longWavelengthPowerOneToFour += spectrum.powerByDegree[degree];
    }
    for (std::size_t degree = 6U; degree <= 10U; ++degree) {
        spectrum.shortWavelengthPowerSixToTen += spectrum.powerByDegree[degree];
    }
    spectrum.longToShortPowerRatio =
        spectrum.shortWavelengthPowerSixToTen > 0.0
            ? (spectrum.longWavelengthPowerOneToFour / spectrum.shortWavelengthPowerSixToTen)
            : 0.0;
    return spectrum;
}

struct HelmholtzHodgeVelocitySpectrum {
    double poloidalEnergy = 0.0;
    double toroidalEnergy = 0.0;
    double poloidalEnergyFraction = 0.0;
    double toroidalEnergyFraction = 0.0;
    double differentialToroidalEnergyFraction = 0.0;
};

// Computes spherical Helmholtz-Hodge poloidal vs toroidal kinetic-energy fractions over degrees l = 1..10 via
// integration by parts on S^2: E_pol(l) = P_{div}(l) / (l*(l+1)), E_tor(l) = P_{curl}(l) / (l*(l+1)).
[[nodiscard]] inline HelmholtzHodgeVelocitySpectrum computeHelmholtzHodgeVelocitySpectrum(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> velocityEastMetersPerSecond,
    std::span<const double> velocityNorthMetersPerSecond) {
    HelmholtzHodgeVelocitySpectrum result{};
    const std::uint32_t cellCount = grid.totalCellCount;
    if (cellCount == 0U || velocityEastMetersPerSecond.size() != cellCount ||
        velocityNorthMetersPerSecond.size() != cellCount) {
        return result;
    }

    std::vector<core::Vector3Double> velocities3D(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        velocities3D[cellIndex] = core::addVectors(
            core::scaleVector(grid.cellEastTangents[cellIndex], velocityEastMetersPerSecond[cellIndex]),
            core::scaleVector(grid.cellNorthTangents[cellIndex], velocityNorthMetersPerSecond[cellIndex]));
    }

    std::vector<double> unitSphereDivergence(cellCount, 0.0);
    std::vector<double> unitSphereVorticity(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        if (!(solidAngle > 0.0)) {
            continue;
        }
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        const core::Vector3Double& selfNormal = grid.cellDirections[cellIndex];
        double outwardFlux = 0.0;
        double circulation = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const std::int8_t edgeSign = grid.cellIncidentEdgeSigns[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborCell =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const core::Vector3Double& outward =
                (edgeSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const core::Vector3Double edgeTangent = core::computeCrossProduct(selfNormal, outward);
            const core::Vector3Double midpointVelocity =
                core::scaleVector(core::addVectors(velocities3D[cellIndex], velocities3D[neighborCell]), 0.5);
            outwardFlux += core::computeDotProduct(midpointVelocity, outward) * edge.edgeArcRadians;
            circulation += core::computeDotProduct(midpointVelocity, edgeTangent) * edge.edgeArcRadians;
        }
        unitSphereDivergence[cellIndex] = outwardFlux / solidAngle;
        unitSphereVorticity[cellIndex] = circulation / solidAngle;
    }

    const auto divergenceSpectrum =
        computeSphericalHarmonicPowerSpectrum(grid, std::span<const double>(unitSphereDivergence));
    const auto vorticitySpectrum =
        computeSphericalHarmonicPowerSpectrum(grid, std::span<const double>(unitSphereVorticity));

    double differentialPoloidal = 0.0;
    double differentialToroidal = 0.0;
    for (std::size_t degree = 1U; degree <= maximumDiagnosticHarmonicDegree; ++degree) {
        const double eigenvalue = static_cast<double>(degree * (degree + 1U));
        const double degreePoloidal = divergenceSpectrum.powerByDegree[degree] / eigenvalue;
        const double degreeToroidal = vorticitySpectrum.powerByDegree[degree] / eigenvalue;
        result.poloidalEnergy += degreePoloidal;
        result.toroidalEnergy += degreeToroidal;
        if (degree >= 2U) {
            differentialPoloidal += degreePoloidal;
            differentialToroidal += degreeToroidal;
        }
    }
    const double totalEnergy = result.poloidalEnergy + result.toroidalEnergy;
    if (totalEnergy > 0.0) {
        result.poloidalEnergyFraction = result.poloidalEnergy / totalEnergy;
        result.toroidalEnergyFraction = result.toroidalEnergy / totalEnergy;
    }
    const double differentialTotal = differentialPoloidal + differentialToroidal;
    if (differentialTotal > 0.0) {
        result.differentialToroidalEnergyFraction = differentialToroidal / differentialTotal;
    }
    return result;
}

} // namespace derivean::simulation::test
