#include "planetary-autopsy/PlanetaryAutopsyMaps.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planetary-autopsy/PortableNetworkGraphicsWriter.hpp"
#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <string>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy {
namespace {

[[nodiscard]] std::uint8_t toByte(double unitValue) noexcept {
    return static_cast<std::uint8_t>(std::clamp(std::lround(std::clamp(unitValue, 0.0, 1.0) * 255.0), 0L, 255L));
}

[[nodiscard]] glm::dvec3 sampleCrustalAgePalette(double normalizedAge) noexcept {
    constexpr std::array<glm::dvec3, 6U> stops{{
        {0.88, 0.14, 0.10},
        {0.96, 0.56, 0.14},
        {0.92, 0.88, 0.24},
        {0.26, 0.74, 0.42},
        {0.14, 0.54, 0.78},
        {0.10, 0.18, 0.48},
    }};
    const double scaled = std::clamp(normalizedAge, 0.0, 1.0) * static_cast<double>(stops.size() - 1U);
    const auto lowerIndex = static_cast<std::size_t>(std::floor(scaled));
    const std::size_t upperIndex = std::min(lowerIndex + 1U, stops.size() - 1U);
    const double fraction = scaled - static_cast<double>(lowerIndex);
    return stops[lowerIndex] * (1.0 - fraction) + stops[upperIndex] * fraction;
}

[[nodiscard]] double computeHillshadeLuminance(double slopeEast, double slopeNorth,
                                               double verticalExaggeration) noexcept {
    const glm::dvec3 lightDirection = glm::normalize(glm::dvec3{-0.58, 0.58, 0.57});
    const glm::dvec3 surfaceNormal =
        glm::normalize(glm::dvec3{-slopeEast * verticalExaggeration, -slopeNorth * verticalExaggeration, 1.0});
    return std::clamp(0.14 + 0.86 * std::clamp(glm::dot(surfaceNormal, lightDirection), 0.0, 1.0), 0.0, 1.0);
}

[[nodiscard]] double evaluateGlobalBedrockElevationMeters(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::PlanetarySurfaceRelief& relief,
    const core::Vector3Double& unitDirection, std::uint32_t& hintTriangleInOut,
    world::voronoiSphere::DelaunayBarycentricLocation& locationOut) noexcept {
    const auto& grid = *columns.grid;
    locationOut = world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, unitDirection, hintTriangleInOut, true);
    const auto& vertices = locationOut.vertexCellIndices;
    const auto& weights = locationOut.barycentricWeights;
    double elevationMeters = columns.elevationMeters[vertices[0U]] * weights[0U] +
                             columns.elevationMeters[vertices[1U]] * weights[1U] +
                             columns.elevationMeters[vertices[2U]] * weights[2U];
    if (relief.hasImpactCraters && relief.impactCatalog && relief.impactSpatialIndex) {
        surfaceExplorer::applyAuthoritativeImpactCraterOverlay(
            grid, *relief.impactCatalog, *relief.impactSpatialIndex, unitDirection, locationOut.nearestCellIndex,
            elevationMeters, nullptr, nullptr, nullptr, &vertices, &weights);
    }
    return elevationMeters;
}

} // namespace

bool exportPlanetaryAutopsyMaps(const simulation::planetColumns::PlanetColumns& columns,
                                const surfaceExplorer::PlanetarySurfaceRelief& relief, const SeedAutopsyReport& report,
                                const std::filesystem::path& outputDirectory, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return false;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double planetRadiusMeters = std::max(relief.referenceRadiusMeters, grid.planetRadiusMeters);
    constexpr std::uint32_t globalWidth = 1'024U;
    constexpr std::uint32_t globalHeight = 512U;
    const std::size_t globalPixelCount = static_cast<std::size_t>(globalWidth) * globalHeight;

    std::vector<double> globalElevationsMeters(globalPixelCount, 0.0);
    std::vector<double> globalCrustAgeMillionYears(globalPixelCount, 0.0);
    std::vector<double> globalFelsicThicknessMeters(globalPixelCount, 0.0);
    std::vector<double> globalConvergencePerSecond(globalPixelCount, 0.0);
    std::vector<double> globalDamageAndShear(globalPixelCount, 0.0);
    constexpr double secondsPerMillionYears = 1.0e6 * simulation::chronology::secondsPerJulianYear;
    const bool hasDeformation = relief.processFields.valid &&
                                relief.processFields.deformation.signedConvergencePerSecond.size() == cellCount &&
                                relief.processFields.deformation.deviatoricShearRatePerSecond.size() == cellCount;

    simulation::planetColumns::dispatchDeterministicChunks(
        globalHeight, 16U, workQueue, [&](std::size_t, std::size_t beginRow, std::size_t endRow) noexcept {
            std::uint32_t hintTriangle = 0U;
            for (std::size_t rowIndex = beginRow; rowIndex < endRow; ++rowIndex) {
                const double latitudeDegrees =
                    90.0 - ((static_cast<double>(rowIndex) + 0.5) / static_cast<double>(globalHeight)) * 180.0;
                for (std::uint32_t columnIndex = 0U; columnIndex < globalWidth; ++columnIndex) {
                    const double longitudeDegrees =
                        -180.0 + ((static_cast<double>(columnIndex) + 0.5) / static_cast<double>(globalWidth)) * 360.0;
                    const auto unitDirection =
                        simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
                    world::voronoiSphere::DelaunayBarycentricLocation location{};
                    const std::size_t pixelOffset = rowIndex * globalWidth + columnIndex;
                    globalElevationsMeters[pixelOffset] =
                        evaluateGlobalBedrockElevationMeters(columns, relief, unitDirection, hintTriangle, location);
                    const auto& vertices = location.vertexCellIndices;
                    const auto& weights = location.barycentricWeights;
                    globalCrustAgeMillionYears[pixelOffset] = (columns.crustAgeSeconds[vertices[0U]] * weights[0U] +
                                                               columns.crustAgeSeconds[vertices[1U]] * weights[1U] +
                                                               columns.crustAgeSeconds[vertices[2U]] * weights[2U]) /
                                                              secondsPerMillionYears;
                    globalFelsicThicknessMeters[pixelOffset] =
                        columns.felsicThicknessMeters[vertices[0U]] * weights[0U] +
                        columns.felsicThicknessMeters[vertices[1U]] * weights[1U] +
                        columns.felsicThicknessMeters[vertices[2U]] * weights[2U];
                    const double damage = columns.brittleDamage[vertices[0U]] * weights[0U] +
                                          columns.brittleDamage[vertices[1U]] * weights[1U] +
                                          columns.brittleDamage[vertices[2U]] * weights[2U];
                    if (hasDeformation) {
                        globalConvergencePerSecond[pixelOffset] =
                            static_cast<double>(
                                relief.processFields.deformation.signedConvergencePerSecond[vertices[0U]]) *
                                weights[0U] +
                            static_cast<double>(
                                relief.processFields.deformation.signedConvergencePerSecond[vertices[1U]]) *
                                weights[1U] +
                            static_cast<double>(
                                relief.processFields.deformation.signedConvergencePerSecond[vertices[2U]]) *
                                weights[2U];
                        const double shearRate =
                            static_cast<double>(
                                relief.processFields.deformation.deviatoricShearRatePerSecond[vertices[0U]]) *
                                weights[0U] +
                            static_cast<double>(
                                relief.processFields.deformation.deviatoricShearRatePerSecond[vertices[1U]]) *
                                weights[1U] +
                            static_cast<double>(
                                relief.processFields.deformation.deviatoricShearRatePerSecond[vertices[2U]]) *
                                weights[2U];
                        const double shearSignal =
                            std::clamp((std::log10(std::max(shearRate, 1.0e-18)) + 17.0) / 3.0, 0.0, 1.0);
                        globalDamageAndShear[pixelOffset] = std::max(damage, 0.85 * shearSignal);
                    } else {
                        globalDamageAndShear[pixelOffset] = damage;
                    }
                }
            }
        });

    std::vector<std::uint8_t> monochromeHillshadePixels(globalPixelCount, 0U);
    std::vector<std::uint8_t> crustalAgeColorPixels(globalPixelCount * 3U, 0U);
    std::vector<std::uint8_t> tectonicBoundaryColorPixels(globalPixelCount * 3U, 0U);
    const double pixelNorthMeters = (std::numbers::pi * planetRadiusMeters) / static_cast<double>(globalHeight);

    for (std::uint32_t rowIndex = 0U; rowIndex < globalHeight; ++rowIndex) {
        const double latitudeRadians =
            (0.5 - (static_cast<double>(rowIndex) + 0.5) / static_cast<double>(globalHeight)) * std::numbers::pi;
        const double pixelEastMeters = std::max(pixelNorthMeters * std::cos(latitudeRadians), 0.08 * pixelNorthMeters);
        const std::uint32_t northRow = rowIndex > 0U ? (rowIndex - 1U) : 0U;
        const std::uint32_t southRow = rowIndex + 1U < globalHeight ? (rowIndex + 1U) : (globalHeight - 1U);
        for (std::uint32_t columnIndex = 0U; columnIndex < globalWidth; ++columnIndex) {
            const std::uint32_t westColumn = (columnIndex + globalWidth - 1U) % globalWidth;
            const std::uint32_t eastColumn = (columnIndex + 1U) % globalWidth;
            const std::size_t offset = static_cast<std::size_t>(rowIndex) * globalWidth + columnIndex;
            const double slopeEast =
                (globalElevationsMeters[static_cast<std::size_t>(rowIndex) * globalWidth + eastColumn] -
                 globalElevationsMeters[static_cast<std::size_t>(rowIndex) * globalWidth + westColumn]) /
                (2.0 * pixelEastMeters);
            const double slopeNorth =
                (globalElevationsMeters[static_cast<std::size_t>(northRow) * globalWidth + columnIndex] -
                 globalElevationsMeters[static_cast<std::size_t>(southRow) * globalWidth + columnIndex]) /
                (2.0 * pixelNorthMeters);
            const double shade = computeHillshadeLuminance(slopeEast, slopeNorth, 30.0);
            monochromeHillshadePixels[offset] = toByte(shade);

            const bool isContinental = globalFelsicThicknessMeters[offset] >= 10'000.0;
            const double ageNormalized = std::clamp(globalCrustAgeMillionYears[offset] / 240.0, 0.0, 1.0);
            const glm::dvec3 ageColor = isContinental ? glm::dvec3{0.26 * shade + 0.06}
                                                      : sampleCrustalAgePalette(ageNormalized) * (0.45 + 0.55 * shade);
            crustalAgeColorPixels[offset * 3U] = toByte(ageColor.r);
            crustalAgeColorPixels[offset * 3U + 1U] = toByte(ageColor.g);
            crustalAgeColorPixels[offset * 3U + 2U] = toByte(ageColor.b);

            glm::dvec3 tectonicColor{shade * 0.68};
            const double convergence = globalConvergencePerSecond[offset];
            const double convergenceWeight =
                convergence > 0.0 ? std::clamp((std::log10(convergence + 1.0e-18) + 16.0) / 2.0, 0.0, 1.0) : 0.0;
            const double divergenceWeight =
                convergence < 0.0 ? std::clamp((std::log10(-convergence + 1.0e-18) + 16.0) / 2.0, 0.0, 1.0) : 0.0;
            const double faultWeight = std::clamp(globalDamageAndShear[offset], 0.0, 1.0);
            tectonicColor =
                tectonicColor * (1.0 - 0.55 * faultWeight) + glm::dvec3{0.95, 0.72, 0.16} * (0.55 * faultWeight);
            tectonicColor = tectonicColor * (1.0 - 0.78 * convergenceWeight) +
                            glm::dvec3{0.96, 0.14, 0.20} * (0.78 * convergenceWeight);
            tectonicColor = tectonicColor * (1.0 - 0.78 * divergenceWeight) +
                            glm::dvec3{0.10, 0.84, 0.96} * (0.78 * divergenceWeight);
            tectonicBoundaryColorPixels[offset * 3U] = toByte(tectonicColor.r);
            tectonicBoundaryColorPixels[offset * 3U + 1U] = toByte(tectonicColor.g);
            tectonicBoundaryColorPixels[offset * 3U + 2U] = toByte(tectonicColor.b);
        }
    }

    const std::string prefix = "seed_" + std::to_string(report.seed) + "_";
    return writeGrayscalePortableNetworkGraphics(outputDirectory / (prefix + "hillshade_monochrome.png"), globalWidth,
                                                 globalHeight, monochromeHillshadePixels) &&
           writeColorPortableNetworkGraphics(outputDirectory / (prefix + "oceanic_crust_age.png"), globalWidth,
                                             globalHeight, crustalAgeColorPixels) &&
           writeColorPortableNetworkGraphics(outputDirectory / (prefix + "tectonic_boundaries_stress.png"), globalWidth,
                                             globalHeight, tectonicBoundaryColorPixels) &&
           detail::exportRegionalZoomHillshadeMap(relief, report, planetRadiusMeters, outputDirectory, workQueue);
}

} // namespace derivean::engine::test::planetaryAutopsy
