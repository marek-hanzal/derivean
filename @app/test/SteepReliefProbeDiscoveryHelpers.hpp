// Steep-relief probe point discovery, pillar cross-section placement, and Ring 2 <-> Ring 3 boundary discrepancy
// helpers for the Seed 597 forward/backward flight stability regression check.
#pragma once

#include "SteepReliefClipmapReadbackHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <limits>
#include <vector>

namespace derivean::application::test {

struct SteepReliefProbePoint {
    double worldEastMeters = 0.0;
    double worldSouthMeters = 0.0;
    double initialDistanceMeters = 0.0;
    double localSlopeMagnitude = 0.0;
    bool isWallEdge = false;
};

struct SteepReliefCrossSection {
    double centerEastMeters = 0.0;
    double centerSouthMeters = 0.0;
    double floorElevationMeters = 0.0;
    double peakElevationMeters = 0.0;
};

[[nodiscard]] inline double measureRingTwoToThreeBoundaryDifferenceMeters(
    const terrain::sparseSdf::ColumnContextClipmapState& clipmapState,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, glm::dvec2 startChart, glm::dvec2 forwardHorizontal,
    glm::dvec2 rightHorizontal) noexcept {
    double maximumDifferenceMeters = 0.0;
    const glm::vec4 ringTwoDescriptor = gridUniforms.clipmapRingOriginsAndSpacing[2U];
    for (double forwardMeters = 40.0; forwardMeters <= 300.0; forwardMeters += 10.0) {
        for (double lateralMeters = -120.0; lateralMeters <= 120.0; lateralMeters += 10.0) {
            const glm::dvec2 point = startChart + forwardHorizontal * forwardMeters + rightHorizontal * lateralMeters;
            const double localEast = (point.x - static_cast<double>(ringTwoDescriptor.x)) / ringTwoDescriptor.z;
            const double localSouth = (point.y - static_cast<double>(ringTwoDescriptor.y)) / ringTwoDescriptor.z;
            if (localEast < 2.0 || localEast > 125.0 || localSouth < 2.0 || localSouth > 125.0) {
                continue;
            }
            const double ringTwoElevation =
                sampleCpuClipmapRingElevationMeters(clipmapState, gridUniforms, point.x, point.y, 2U);
            const double ringThreeElevation =
                sampleCpuClipmapRingElevationMeters(clipmapState, gridUniforms, point.x, point.y, 3U);
            maximumDifferenceMeters =
                std::max(maximumDifferenceMeters, std::abs(ringTwoElevation - ringThreeElevation));
        }
    }
    return maximumDifferenceMeters;
}

inline void discoverSteepReliefProbesAndCrossSections(const terrain::sparseSdf::ColumnContextClipmapState& clipmapState,
                                                      const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                                      glm::dvec2 startChart, glm::dvec2 forwardHorizontal,
                                                      glm::dvec2 rightHorizontal,
                                                      std::vector<SteepReliefProbePoint>& probePointsOut,
                                                      std::vector<SteepReliefCrossSection>& crossSectionsOut) {
    probePointsOut.clear();
    crossSectionsOut.clear();
    double minimumObservedFloor = std::numeric_limits<double>::infinity();
    for (double forwardMeters = 60.0; forwardMeters <= 1000.0; forwardMeters += 24.0) {
        for (double lateralMeters = -200.0; lateralMeters <= 200.0; lateralMeters += 24.0) {
            const glm::dvec2 point = startChart + forwardHorizontal * forwardMeters + rightHorizontal * lateralMeters;
            std::uint32_t unusedRing = 0U;
            minimumObservedFloor =
                std::min(minimumObservedFloor, sampleCpuClipmapBlendedElevationMeters(clipmapState, gridUniforms,
                                                                                      point.x, point.y, unusedRing));
        }
    }
    for (double forwardMeters = 70.0; forwardMeters <= 1000.0; forwardMeters += 24.0) {
        for (double lateralMeters = -200.0; lateralMeters <= 200.0; lateralMeters += 24.0) {
            const glm::dvec2 point = startChart + forwardHorizontal * forwardMeters + rightHorizontal * lateralMeters;
            std::uint32_t unusedRing = 0U;
            const double centerElevation =
                sampleCpuClipmapBlendedElevationMeters(clipmapState, gridUniforms, point.x, point.y, unusedRing);
            const double eastElevation =
                sampleCpuClipmapBlendedElevationMeters(clipmapState, gridUniforms, point.x + 6.0, point.y, unusedRing);
            const double westElevation =
                sampleCpuClipmapBlendedElevationMeters(clipmapState, gridUniforms, point.x - 6.0, point.y, unusedRing);
            const double southElevation =
                sampleCpuClipmapBlendedElevationMeters(clipmapState, gridUniforms, point.x, point.y + 6.0, unusedRing);
            const double northElevation =
                sampleCpuClipmapBlendedElevationMeters(clipmapState, gridUniforms, point.x, point.y - 6.0, unusedRing);
            const double slopeMagnitude =
                std::hypot((eastElevation - westElevation) / 12.0, (southElevation - northElevation) / 12.0);
            const double gradientMeters =
                std::max(std::abs(eastElevation - westElevation), std::abs(southElevation - northElevation));
            const double heightAboveFloor = centerElevation - minimumObservedFloor;
            if (heightAboveFloor >= 45.0 && gradientMeters < 18.0 && probePointsOut.size() < 80U) {
                probePointsOut.push_back(SteepReliefProbePoint{point.x, point.y, forwardMeters, slopeMagnitude, false});
                const bool farFromExisting = std::none_of(
                    crossSectionsOut.begin(), crossSectionsOut.end(), [&](const SteepReliefCrossSection& section) {
                        return std::hypot(section.centerEastMeters - point.x, section.centerSouthMeters - point.y) <
                               75.0;
                    });
                if (farFromExisting && crossSectionsOut.size() < 16U) {
                    crossSectionsOut.push_back(
                        SteepReliefCrossSection{point.x, point.y, minimumObservedFloor, centerElevation});
                }
            } else if (heightAboveFloor >= 15.0 && gradientMeters >= 24.0 && probePointsOut.size() < 140U) {
                probePointsOut.push_back(SteepReliefProbePoint{point.x, point.y, forwardMeters, slopeMagnitude, true});
            }
        }
    }
}

} // namespace derivean::application::test
