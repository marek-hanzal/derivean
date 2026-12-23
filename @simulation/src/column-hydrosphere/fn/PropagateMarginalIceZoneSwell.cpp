#include "column-hydrosphere/fn/PropagateMarginalIceZoneSwell.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateWaveIceInteraction.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <queue>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

// Nominal 10 s Antarctic MIZ swell reference attenuation rate used to rank competing wave paths in max-heap Dijkstra
// so a calm sheltered coastal cove cannot shadow an adjacent storm ocean from penetrating the ice pack.
constexpr double referenceMarginalIceSwellAttenuationPerMeter = 1.5e-5;

struct MarginalIceQueueNode {
    double referenceHeightMeters = 0.0;
    double distanceMeters = 0.0;
    std::uint32_t cellIndex = 0U;

    [[nodiscard]] bool operator<(const MarginalIceQueueNode& other) const noexcept {
        if (referenceHeightMeters != other.referenceHeightMeters) {
            return referenceHeightMeters < other.referenceHeightMeters;
        }
        if (distanceMeters != other.distanceMeters) {
            return distanceMeters > other.distanceMeters;
        }
        return cellIndex > other.cellIndex;
    }
};

[[nodiscard]] double computeColumnSeaIceThicknessMeters(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                        const planetColumns::PlanetColumns& columns,
                                                        std::uint32_t columnIndex, double iceFraction) noexcept {
    if (!(iceFraction > 1.0e-4) || columnIndex >= columns.surfaceIceMassKilograms.size()) {
        return 0.0;
    }
    const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
    const double meanThicknessMeters =
        std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]) / (area * seaIceDensityKilogramsPerCubicMeter);
    return meanThicknessMeters / std::max(iceFraction, 0.05);
}

[[nodiscard]] core::Vector3Double transportWaveDirectionAcrossEdge(core::Vector3Double sourceDirectionUnit,
                                                                   core::Vector3Double targetDirectionUnit,
                                                                   core::Vector3Double waveTangentUnit) noexcept {
    const core::Vector3Double chord = core::subtractVectors(targetDirectionUnit, sourceDirectionUnit);
    const double chordLength = core::computeVectorLength(chord);
    if (!(chordLength > 1.0e-12)) {
        return waveTangentUnit;
    }
    const core::Vector3Double projectedWave = core::subtractVectors(
        waveTangentUnit,
        core::scaleVector(targetDirectionUnit, core::computeDotProduct(waveTangentUnit, targetDirectionUnit)));
    const double projectedLength = core::computeVectorLength(projectedWave);
    if (projectedLength > 1.0e-6) {
        return core::scaleVector(projectedWave, 1.0 / projectedLength);
    }
    const core::Vector3Double inwardTangent = core::subtractVectors(
        chord, core::scaleVector(targetDirectionUnit, core::computeDotProduct(chord, targetDirectionUnit)));
    const double inwardLength = core::computeVectorLength(inwardTangent);
    return inwardLength > 1.0e-12 ? core::scaleVector(inwardTangent, 1.0 / inwardLength)
                                  : core::Vector3Double{1.0, 0.0, 0.0};
}

} // namespace

void propagateMarginalIceZoneSwell(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                   const planetColumns::PlanetColumns& columns,
                                   std::span<const std::uint8_t> openWaterMask,
                                   PlanetaryOceanWindWaveField& fieldInOut) {
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U || fieldInOut.columnSamples.size() != cellCount || openWaterMask.size() != cellCount ||
        columns.surfaceIceFraction.size() != cellCount) {
        return;
    }

    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const double gravity = std::max(fieldInOut.surfaceGravityMetersPerSecondSquared, 0.1);
    constexpr double infinityMeters = std::numeric_limits<double>::infinity();

    std::vector<double> columnWaterDepthMeters(cellCount, 0.0);
    std::vector<double> penetrationDistanceMeters(cellCount, infinityMeters);
    std::vector<double> bestReferenceHeightMeters(cellCount, 0.0);
    std::vector<std::uint8_t> wetIceColumnMask(cellCount, 0U);
    std::priority_queue<MarginalIceQueueNode> queue;
    bool anyWetIceColumn = false;

    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 0.0);
        const double waterDepthMeters = (area > 0.0 && columns.waterMassKilograms[columnIndex] > 0.0)
                                            ? (columns.waterMassKilograms[columnIndex] /
                                               (area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                                            : 0.0;
        columnWaterDepthMeters[columnIndex] = waterDepthMeters;
        const double iceFraction = std::clamp(columns.surfaceIceFraction[columnIndex], 0.0, 1.0);
        if (waterDepthMeters > minimumOceanWaveWaterDepthMeters && iceFraction > 1.0e-4) {
            wetIceColumnMask[columnIndex] = 1U;
            anyWetIceColumn = true;
        }
        // Seed strongest-swell propagation from wave-bearing open water (< 15% ice cover).
        const double sourceHeightMeters =
            static_cast<double>(fieldInOut.columnSamples[columnIndex].significantWaveHeightMeters);
        if (openWaterMask[columnIndex] != 0U && iceFraction < 0.15 && sourceHeightMeters > 1.0e-3) {
            penetrationDistanceMeters[columnIndex] = 0.0;
            bestReferenceHeightMeters[columnIndex] = sourceHeightMeters;
            queue.push(MarginalIceQueueNode{sourceHeightMeters, 0.0, columnIndex});
        }
    }
    if (!anyWetIceColumn) {
        return;
    }

    std::vector<ColumnOceanWindWaveSample> propagatedSwell(cellCount);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (penetrationDistanceMeters[columnIndex] == 0.0) {
            propagatedSwell[columnIndex] = fieldInOut.columnSamples[columnIndex];
        }
    }

    while (!queue.empty()) {
        const MarginalIceQueueNode current = queue.top();
        queue.pop();
        if (current.referenceHeightMeters < bestReferenceHeightMeters[current.cellIndex] ||
            (current.referenceHeightMeters == bestReferenceHeightMeters[current.cellIndex] &&
             current.distanceMeters > penetrationDistanceMeters[current.cellIndex]) ||
            current.distanceMeters >= maximumMarginalIceZonePropagationMeters) {
            continue;
        }
        const core::Vector3Double& currentDirection = grid.cellDirections[current.cellIndex];
        const ColumnOceanWindWaveSample& sourceSample = propagatedSwell[current.cellIndex];
        const core::Vector3Double sourceWaveTangent{
            sourceSample.dominantWaveDirectionX,
            sourceSample.dominantWaveDirectionY,
            sourceSample.dominantWaveDirectionZ,
        };
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[current.cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[current.cellIndex][slot];
            if (neighborIndex >= cellCount || wetIceColumnMask[neighborIndex] == 0U) {
                continue;
            }
            const core::Vector3Double& neighborDirection = grid.cellDirections[neighborIndex];
            const double chordLength =
                core::computeVectorLength(core::subtractVectors(neighborDirection, currentDirection));
            const double arcMeters = 2.0 * planetRadiusMeters * std::asin(std::clamp(0.5 * chordLength, 0.0, 1.0));
            const double candidateDistance = current.distanceMeters + arcMeters;
            if (!(candidateDistance <= maximumMarginalIceZonePropagationMeters)) {
                continue;
            }
            const double candidateReferenceHeight =
                current.referenceHeightMeters *
                std::exp(-0.5 * referenceMarginalIceSwellAttenuationPerMeter * arcMeters);
            const bool strictlyStronger = candidateReferenceHeight > bestReferenceHeightMeters[neighborIndex];
            const bool tiedShorter = candidateReferenceHeight == bestReferenceHeightMeters[neighborIndex] &&
                                     candidateDistance < penetrationDistanceMeters[neighborIndex];
            if (strictlyStronger || tiedShorter) {
                bestReferenceHeightMeters[neighborIndex] = candidateReferenceHeight;
                penetrationDistanceMeters[neighborIndex] = candidateDistance;
                const core::Vector3Double transportedDirection =
                    transportWaveDirectionAcrossEdge(currentDirection, neighborDirection, sourceWaveTangent);
                ColumnOceanWindWaveSample nextSample = sourceSample;
                nextSample.dominantWaveDirectionX = static_cast<float>(transportedDirection.coordinateX);
                nextSample.dominantWaveDirectionY = static_cast<float>(transportedDirection.coordinateY);
                nextSample.dominantWaveDirectionZ = static_cast<float>(transportedDirection.coordinateZ);
                nextSample.marginalIcePenetrationMeters = static_cast<float>(candidateDistance);
                propagatedSwell[neighborIndex] = nextSample;
                queue.push(MarginalIceQueueNode{candidateReferenceHeight, candidateDistance, neighborIndex});
            }
        }
    }

    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (wetIceColumnMask[columnIndex] == 0U) {
            continue;
        }
        ColumnOceanWindWaveSample& targetSample = fieldInOut.columnSamples[columnIndex];
        const double iceFraction = std::clamp(columns.surfaceIceFraction[columnIndex], 0.0, 1.0);
        const double iceThicknessMeters = computeColumnSeaIceThicknessMeters(grid, columns, columnIndex, iceFraction);
        const double waterDepthMeters = columnWaterDepthMeters[columnIndex];
        const double localWindWaveHeightMeters = static_cast<double>(targetSample.significantWaveHeightMeters);
        const bool isConsolidatedPackIce = iceFraction >= packIceWindFetchBlockingFraction;

        if (!std::isfinite(penetrationDistanceMeters[columnIndex])) {
            if (isConsolidatedPackIce || !(localWindWaveHeightMeters > 1.0e-3)) {
                // Deep interior pack ice and calm unreached ice keep full ceiling penetration so barycentric
                // interpolation across the MIZ cutoff stays strictly monotonic (zero wave revival artifact).
                targetSample.marginalIcePenetrationMeters = static_cast<float>(maximumMarginalIceZonePropagationMeters);
            } else {
                targetSample.seaIceFlexuralBreakupFraction =
                    static_cast<float>(evaluateFiniteDepthSeaIceFlexuralBreakupFraction(
                        waterDepthMeters, iceThicknessMeters, localWindWaveHeightMeters,
                        static_cast<double>(targetSample.peakWavePeriodSeconds), gravity));
            }
            continue;
        }

        const double penetrationMeters = penetrationDistanceMeters[columnIndex];
        const double horizonTaper =
            1.0 - math::evaluateSmoothStep(0.85 * maximumMarginalIceZonePropagationMeters,
                                           maximumMarginalIceZonePropagationMeters, penetrationMeters);
        const ColumnOceanWindWaveSample& incomingSample = propagatedSwell[columnIndex];
        const double taperedIncomingHeightMeters =
            static_cast<double>(incomingSample.significantWaveHeightMeters) * horizonTaper;
        double attenuatedIncomingHeightMeters = 0.0;
        if (taperedIncomingHeightMeters > 1.0e-3 && incomingSample.peakWavePeriodSeconds > 0.1f) {
            const double incomingPeakAngularFrequency =
                (2.0 * std::numbers::pi) / static_cast<double>(incomingSample.peakWavePeriodSeconds);
            attenuatedIncomingHeightMeters =
                taperedIncomingHeightMeters * evaluateMeylanIceAmplitudeTransmission(incomingPeakAngularFrequency,
                                                                                     iceFraction, iceThicknessMeters,
                                                                                     penetrationMeters);
        }

        const bool adoptPropagatedSwell = isConsolidatedPackIce
                                              ? (taperedIncomingHeightMeters > 1.0e-3)
                                              : (attenuatedIncomingHeightMeters > localWindWaveHeightMeters);
        if (adoptPropagatedSwell) {
            targetSample.significantWaveHeightMeters = static_cast<float>(taperedIncomingHeightMeters);
            targetSample.peakWavePeriodSeconds = incomingSample.peakWavePeriodSeconds;
            targetSample.peakWavelengthMeters = incomingSample.peakWavelengthMeters;
            targetSample.dominantWaveDirectionX = incomingSample.dominantWaveDirectionX;
            targetSample.dominantWaveDirectionY = incomingSample.dominantWaveDirectionY;
            targetSample.dominantWaveDirectionZ = incomingSample.dominantWaveDirectionZ;
            targetSample.marginalIcePenetrationMeters = static_cast<float>(penetrationMeters);
        } else {
            targetSample.marginalIcePenetrationMeters =
                isConsolidatedPackIce ? static_cast<float>(penetrationMeters) : 0.0f;
        }

        const double effectiveHeightMeters =
            adoptPropagatedSwell ? attenuatedIncomingHeightMeters : localWindWaveHeightMeters;
        targetSample.seaIceFlexuralBreakupFraction =
            static_cast<float>(evaluateFiniteDepthSeaIceFlexuralBreakupFraction(
                waterDepthMeters, iceThicknessMeters, effectiveHeightMeters,
                static_cast<double>(targetSample.peakWavePeriodSeconds), gravity));
    }
}

} // namespace derivean::simulation::columnHydrosphere
