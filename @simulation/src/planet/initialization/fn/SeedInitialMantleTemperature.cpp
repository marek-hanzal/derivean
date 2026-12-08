#include "planet/initialization/fn/SeedInitialMantleTemperature.hpp"

#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/initialization/fn/ResolveInitialMantleTemperatureField.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

namespace {

void removeAreaWeightedMean(
    const sphere::VoronoiSphereGrid& grid,
    std::vector<double>& field
) noexcept {
    if (grid.totalSurfaceAreaSquareMeters <= 0.0 || field.size() < grid.totalCellCount) {
        return;
    }
    double weightedSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        weightedSum += field[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
    }
    const double meanValue = weightedSum / grid.totalSurfaceAreaSquareMeters;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        field[cellIndex] -= meanValue;
    }
}

void diffuseScalarFieldByPhysicalLength(
    const sphere::VoronoiSphereGrid& grid,
    std::vector<double>& field,
    double smoothingLengthMeters,
    double minimumCellAreaSquareMeters
) {
    if (smoothingLengthMeters <= 0.0 || grid.totalCellCount == 0U || minimumCellAreaSquareMeters <= 0.0 ||
        field.size() < grid.totalCellCount) {
        return;
    }
    const double totalDiffusivityTime = 0.5 * smoothingLengthMeters * smoothingLengthMeters;
    // Orthogonal SCVT Voronoi-Delaunay Laplacian sum(L_ij / d_ij) ~= 3.5 -> 0.22 * A_min keeps explicit stability < 0.78.
    const double maximumSafeStep = 0.22 * minimumCellAreaSquareMeters;
    const int stepCount = std::clamp(
        static_cast<int>(std::ceil(totalDiffusivityTime / std::max(maximumSafeStep, 1.0))),
        1,
        128
    );
    const double stepDiffusivityTime = std::min(totalDiffusivityTime / static_cast<double>(stepCount), maximumSafeStep);

    std::vector<double> fluxAccumulator(grid.totalCellCount, 0.0);
    for (int stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        std::fill(fluxAccumulator.begin(), fluxAccumulator.end(), 0.0);
        for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
            const double geometricFactor = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            const double flux = geometricFactor * (field[edge.firstCellIndex] - field[edge.secondCellIndex]);
            fluxAccumulator[edge.firstCellIndex] -= flux;
            fluxAccumulator[edge.secondCellIndex] += flux;
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            field[cellIndex] += stepDiffusivityTime * fluxAccumulator[cellIndex] *
                                grid.cellInverseAreasPerSquareMeter[cellIndex];
        }
    }
}

} // namespace

InitialMantleTemperatureDeltas seedInitialMantleTemperature(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration
) {
    const std::uint32_t totalCellCount = grid.totalCellCount;
    const auto& interiorConfiguration = configuration.interiorConfiguration;
    const bool twoLayerActive = interior::isTwoLayerMantleConvectionActive(interiorConfiguration);
    InitialMantleTemperatureDeltas initialDeltas{
        std::vector<double>(totalCellCount, 0.0),
        std::vector<double>(totalCellCount, 0.0),
        std::vector<double>(totalCellCount, 0.0),
    };

    if (twoLayerActive && totalCellCount > 0U) {
        double minimumCellArea = grid.cellAreasSquareMeters[0];
        for (std::uint32_t cellIndex = 1U; cellIndex < totalCellCount; ++cellIndex) {
            minimumCellArea = std::min(minimumCellArea, grid.cellAreasSquareMeters[cellIndex]);
        }

        // Post-Theia tiny zero-mean thermal fluctuations smoothed over a physical correlation length
        // and normalized by area-weighted RMS so volcanic plumes self-nucleate organically (#106).
        std::vector<double> upperPerturbation(totalCellCount, 0.0);
        std::vector<double> lowerPerturbation(totalCellCount, 0.0);
        if (interiorConfiguration.initialMantlePerturbationRmsKelvin > 0.0) {
            for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
                upperPerturbation[cellIndex] =
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, 200000ULL + cellIndex);
                lowerPerturbation[cellIndex] =
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, 400000ULL + cellIndex);
            }
            removeAreaWeightedMean(grid, upperPerturbation);
            removeAreaWeightedMean(grid, lowerPerturbation);
            diffuseScalarFieldByPhysicalLength(
                grid, upperPerturbation, interiorConfiguration.initialMantlePerturbationSmoothingLengthMeters, minimumCellArea
            );
            diffuseScalarFieldByPhysicalLength(
                grid, lowerPerturbation, interiorConfiguration.initialMantlePerturbationSmoothingLengthMeters, minimumCellArea
            );
            removeAreaWeightedMean(grid, upperPerturbation);
            removeAreaWeightedMean(grid, lowerPerturbation);

            double upperSquaredAreaSum = 0.0;
            double lowerSquaredAreaSum = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
                const double cellArea = grid.cellAreasSquareMeters[cellIndex];
                upperSquaredAreaSum += upperPerturbation[cellIndex] * upperPerturbation[cellIndex] * cellArea;
                lowerSquaredAreaSum += lowerPerturbation[cellIndex] * lowerPerturbation[cellIndex] * cellArea;
            }
            const double upperRms = (grid.totalSurfaceAreaSquareMeters > 0.0)
                ? std::sqrt(upperSquaredAreaSum / grid.totalSurfaceAreaSquareMeters)
                : 0.0;
            const double lowerRms = (grid.totalSurfaceAreaSquareMeters > 0.0)
                ? std::sqrt(lowerSquaredAreaSum / grid.totalSurfaceAreaSquareMeters)
                : 0.0;
            const double targetRms = interiorConfiguration.initialMantlePerturbationRmsKelvin;
            const double upperScale = (upperRms > 1.0e-12) ? (targetRms / upperRms) : 0.0;
            const double lowerScale = (lowerRms > 1.0e-12) ? (targetRms / lowerRms) : 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
                upperPerturbation[cellIndex] *= upperScale;
                lowerPerturbation[cellIndex] *= lowerScale;
            }
        }

        // Optional disabled-by-default legacy Gaussian plume fallback.
        if (interiorConfiguration.enableSeededPlumeFallback && interiorConfiguration.initialMantlePlumeCount > 0U &&
            interiorConfiguration.plumeExcessTemperatureKelvin > 0.0) {
            std::vector<math::Vector3Double> plumeAxes;
            plumeAxes.reserve(interiorConfiguration.initialMantlePlumeCount);
            for (std::uint32_t plumeIndex = 0U; plumeIndex < interiorConfiguration.initialMantlePlumeCount; ++plumeIndex) {
                const std::uint64_t baseHash = 1300ULL + static_cast<std::uint64_t>(plumeIndex) * 16ULL;
                math::Vector3Double axis = math::normalizeVector(math::Vector3Double{
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, baseHash + 1ULL),
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, baseHash + 2ULL),
                    math::sampleDeterministicSignedUnit(configuration.randomSeed, baseHash + 3ULL),
                });
                if (math::computeVectorLengthSquared(axis) < 0.5) {
                    axis = math::Vector3Double{0.0, 1.0, 0.0};
                }
                plumeAxes.push_back(axis);
            }
            const double radiusRadians = std::max(interiorConfiguration.plumeAngularRadiusRadians, 0.02);
            const double inverseTwoSigmaSquared = 1.0 / (2.0 * radiusRadians * radiusRadians);
            for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
                const math::Vector3Double& direction = grid.cellDirections[cellIndex];
                double plumeExcess = 0.0;
                for (const math::Vector3Double& plumeAxis : plumeAxes) {
                    const double cosineAngle = std::clamp(math::computeDotProduct(direction, plumeAxis), -1.0, 1.0);
                    const double angularDistance = std::acos(cosineAngle);
                    plumeExcess = std::max(
                        plumeExcess,
                        interiorConfiguration.plumeExcessTemperatureKelvin *
                            std::exp(-angularDistance * angularDistance * inverseTwoSigmaSquared)
                    );
                }
                upperPerturbation[cellIndex] += plumeExcess;
            }
            removeAreaWeightedMean(grid, upperPerturbation);
        }

        const double upperBaseDelta =
            interior::computeUpperMantleInitialReferenceTemperatureKelvin(interiorConfiguration) -
            interiorConfiguration.initialMantlePotentialTemperatureKelvin;
        const double lowerBaseDelta =
            interior::computeLowerMantleInitialReferenceTemperatureKelvin(interiorConfiguration) -
            interiorConfiguration.initialMantlePotentialTemperatureKelvin;
        for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
            initialDeltas.upperKelvin[cellIndex] = upperBaseDelta + upperPerturbation[cellIndex];
            initialDeltas.lowerKelvin[cellIndex] = lowerBaseDelta + lowerPerturbation[cellIndex];
        }

        resolveInitialMantleTemperatureField(
            grid, initialDeltas.upperKelvin, interiorConfiguration.broadInhibitionLengthMeters, initialDeltas.broadUpperKelvin
        );
    }
    return initialDeltas;
}

} // namespace derivean::simulation::planet
