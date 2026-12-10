#include "secular-thermal/fn/ComputeAnnualInsolationWeights.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::secularThermal {

std::vector<double> computeAnnualInsolationWeights(const sphere::VoronoiSphereGrid& grid,
                                                   double axialObliquityRadians) {
    const std::size_t cellCount = grid.totalCellCount;
    std::vector<double> weights(cellCount, 0.25);
    if (cellCount == 0U || grid.totalSurfaceAreaSquareMeters <= 0.0) {
        return weights;
    }

    const double sineObliquity = std::sin(axialObliquityRadians);
    constexpr int orbitalQuadratureSamples = 32;
    double weightedInsolationSum = 0.0;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double sineLatitude = std::clamp(direction.coordinateY, -1.0, 1.0);
        const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - sineLatitude * sineLatitude));
        double annualMeanCosineZenith = 0.0;
        for (int sampleIndex = 0; sampleIndex < orbitalQuadratureSamples; ++sampleIndex) {
            const double orbitalLongitude = (2.0 * std::numbers::pi * (static_cast<double>(sampleIndex) + 0.5)) /
                                            static_cast<double>(orbitalQuadratureSamples);
            const double sineDeclination = sineObliquity * std::sin(orbitalLongitude);
            const double cosineDeclination = std::sqrt(std::max(0.0, 1.0 - sineDeclination * sineDeclination));
            const double tangentProduct = cosineLatitude > 1.0e-12 && cosineDeclination > 1.0e-12
                                              ? -(sineLatitude * sineDeclination) / (cosineLatitude * cosineDeclination)
                                              : (sineLatitude * sineDeclination >= 0.0 ? -1.0 : 1.0);
            const double sunsetHourAngle = std::acos(std::clamp(tangentProduct, -1.0, 1.0));
            const double dailyMean = (sunsetHourAngle * sineLatitude * sineDeclination +
                                      cosineLatitude * cosineDeclination * std::sin(sunsetHourAngle)) /
                                     std::numbers::pi;
            annualMeanCosineZenith += std::max(0.0, dailyMean);
        }
        annualMeanCosineZenith /= static_cast<double>(orbitalQuadratureSamples);
        weights[cellIndex] = annualMeanCosineZenith;
        weightedInsolationSum += annualMeanCosineZenith * grid.cellAreasSquareMeters[cellIndex];
    }

    const double insolationNormalization =
        weightedInsolationSum > 0.0 ? (0.25 * grid.totalSurfaceAreaSquareMeters / weightedInsolationSum) : 0.25;
    for (double& weight : weights) {
        weight *= insolationNormalization;
    }
    return weights;
}

} // namespace derivean::simulation::secularThermal
