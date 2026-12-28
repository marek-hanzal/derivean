#include "planetary-autopsy/PlanetaryArtifactDetectors.hpp"

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy {
namespace {

// Samples concentric azimuthal rings around a local surface feature to quantify radial "compass-stamp" symmetry.
// Perfect circular symmetry gives azimuthal anisotropy -> 0.0; strike-deformed or eroded landforms score >> 0.0.
[[nodiscard]] double measureAzimuthalRingAnisotropy(const surfaceExplorer::PlanetarySurfaceRelief& relief,
                                                    const glm::dvec3& centerDirectionUnit, double radiusMeters,
                                                    const std::array<double, 3U>& ringRadiiMeters,
                                                    double filterWidthMeters) noexcept {
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(centerDirectionUnit, eastAxis, northAxis);
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    const auto sampleSolidBedElevation = [&](const glm::dvec3& direction) noexcept -> double {
        double continuousElevation = 0.0;
        const auto sample = surfaceExplorer::samplePlanetarySurfaceWithHint(
            relief, direction, triangleHint, &continuousElevation, nullptr, nullptr, true, nullptr, filterWidthMeters);
        return sample.oceanSurfaceDecomposition.hasWater ? sample.oceanSurfaceDecomposition.solidBedElevationMeters
                                                         : continuousElevation;
    };
    const double centerElevation = sampleSolidBedElevation(centerDirectionUnit);

    constexpr std::uint32_t azimuthCount = 24U;
    double anisotropySum = 0.0;
    for (const double ringRadiusMeters : ringRadiiMeters) {
        const double angularRadiusRadians = ringRadiusMeters / std::max(radiusMeters, 1.0);
        const double cosineAngle = std::cos(angularRadiusRadians);
        const double sineAngle = std::sin(angularRadiusRadians);
        std::array<double, azimuthCount> ringElevations{};
        double ringMean = 0.0;
        for (std::uint32_t angleIndex = 0U; angleIndex < azimuthCount; ++angleIndex) {
            const double azimuthRadians =
                (2.0 * std::numbers::pi * static_cast<double>(angleIndex)) / static_cast<double>(azimuthCount);
            const glm::dvec3 direction =
                glm::normalize(cosineAngle * centerDirectionUnit + sineAngle * (std::cos(azimuthRadians) * eastAxis +
                                                                                std::sin(azimuthRadians) * northAxis));
            const double sampledElevation = sampleSolidBedElevation(direction);
            ringElevations[angleIndex] = sampledElevation;
            ringMean += sampledElevation;
        }
        ringMean /= static_cast<double>(azimuthCount);
        double variance = 0.0;
        for (const double elevation : ringElevations) {
            const double delta = elevation - ringMean;
            variance += delta * delta;
        }
        const double azimuthalStandardDeviation = std::sqrt(variance / static_cast<double>(azimuthCount));
        const double radialReliefScale = std::max(std::abs(centerElevation - ringMean), 35.0);
        anisotropySum += azimuthalStandardDeviation / radialReliefScale;
    }
    return anisotropySum / static_cast<double>(ringRadiiMeters.size());
}

} // namespace

RadialStampAndSpikeMetrics computeRadialStampAndSpikeMetrics(const simulation::planetColumns::PlanetColumns& columns,
                                                             const surfaceExplorer::PlanetarySurfaceRelief& relief) {
    RadialStampAndSpikeMetrics metrics{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return metrics;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double planetRadiusMeters = std::max(relief.referenceRadiusMeters, grid.planetRadiusMeters);

    struct VolcanicCandidate {
        std::uint32_t cellIndex = 0U;
        double edificeThicknessMeters = 0.0;
    };

    std::vector<VolcanicCandidate> volcanicCandidates;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double totalEdifice = columns.maficVolcanicEdificeThicknessMeters[cellIndex] +
                                    columns.felsicVolcanicEdificeThicknessMeters[cellIndex];
        if (totalEdifice < 250.0) {
            continue;
        }
        bool isLocalMaximum = true;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const auto& edge = grid.edges[grid.cellIncidentEdgeIndices[cellIndex][slot]];
            const std::uint32_t neighbor =
                edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
            if (neighbor < cellCount && (columns.maficVolcanicEdificeThicknessMeters[neighbor] +
                                         columns.felsicVolcanicEdificeThicknessMeters[neighbor]) > totalEdifice) {
                isLocalMaximum = false;
                break;
            }
        }
        if (isLocalMaximum) {
            volcanicCandidates.push_back({cellIndex, totalEdifice});
        }
    }
    std::ranges::sort(volcanicCandidates, [](const VolcanicCandidate& first, const VolcanicCandidate& second) noexcept {
        return first.edificeThicknessMeters > second.edificeThicknessMeters;
    });
    const std::size_t auditedVolcanicCount = std::min<std::size_t>(volcanicCandidates.size(), 4U);
    metrics.volcanicProvinceCount = static_cast<std::uint32_t>(volcanicCandidates.size());
    if (auditedVolcanicCount > 0U) {
        double anisotropySum = 0.0;
        double minimumAnisotropy = 1.0e9;
        for (std::size_t index = 0U; index < auditedVolcanicCount; ++index) {
            const auto& direction = grid.cellDirections[volcanicCandidates[index].cellIndex];
            const glm::dvec3 unitDirection{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
            const double anisotropy = measureAzimuthalRingAnisotropy(relief, unitDirection, planetRadiusMeters,
                                                                     {6'000.0, 16'000.0, 30'000.0}, 1'000.0);
            anisotropySum += anisotropy;
            minimumAnisotropy = std::min(minimumAnisotropy, anisotropy);
        }
        metrics.volcanicMeanAzimuthalAnisotropy = anisotropySum / static_cast<double>(auditedVolcanicCount);
        metrics.volcanicMinimumAzimuthalAnisotropy = minimumAnisotropy;
    }

    const auto& macroCraters = columns.impactCraters.macroCraters;
    metrics.survivingMacroCraterCount = static_cast<std::uint32_t>(macroCraters.size());
    if (!macroCraters.empty()) {
        struct CraterCandidate {
            std::size_t index = 0U;
            double residualReliefMeters = 0.0;
        };

        std::vector<CraterCandidate> craterCandidates;
        craterCandidates.reserve(macroCraters.size());
        double degradationSum = 0.0;
        for (std::size_t index = 0U; index < macroCraters.size(); ++index) {
            const auto& record = macroCraters[index];
            const double degradation = std::clamp(static_cast<double>(record.degradationFraction), 0.0, 1.0);
            degradationSum += degradation;
            const double rawRelief =
                (static_cast<double>(record.excavationDepthMeters) + static_cast<double>(record.rimHeightMeters)) *
                (1.0 - degradation);
            const double residualRelief =
                std::max(0.0, rawRelief - std::max(static_cast<double>(record.burialFillMeters), 0.0));
            metrics.maximumSurvivingCraterReliefMeters =
                std::max(metrics.maximumSurvivingCraterReliefMeters, residualRelief);
            craterCandidates.push_back({index, residualRelief});
        }
        metrics.meanSurvivingCraterDegradationFraction = degradationSum / static_cast<double>(macroCraters.size());
        std::ranges::sort(craterCandidates, [](const CraterCandidate& first, const CraterCandidate& second) noexcept {
            return first.residualReliefMeters > second.residualReliefMeters;
        });
        const std::size_t auditedCraterCount = std::min<std::size_t>(craterCandidates.size(), 4U);
        double craterAnisotropySum = 0.0;
        for (std::size_t index = 0U; index < auditedCraterCount; ++index) {
            const auto& record = macroCraters[craterCandidates[index].index];
            const glm::dvec3 centerDirection = glm::normalize(glm::dvec3{static_cast<double>(record.centerDirectionX),
                                                                         static_cast<double>(record.centerDirectionY),
                                                                         static_cast<double>(record.centerDirectionZ)});
            const double rimRadius = std::max(static_cast<double>(record.rimRadiusMeters), 2'000.0);
            craterAnisotropySum += measureAzimuthalRingAnisotropy(
                relief, centerDirection, planetRadiusMeters, {0.45 * rimRadius, 0.95 * rimRadius, 1.45 * rimRadius},
                std::clamp(rimRadius * 0.15, 250.0, 4'000.0));
        }
        metrics.matureCraterMeanAzimuthalAnisotropy = craterAnisotropySum / static_cast<double>(auditedCraterCount);
    }

    detail::populateIsolatedSpikeAuditWithBorehole(columns, metrics);
    return metrics;
}

} // namespace derivean::engine::test::planetaryAutopsy
