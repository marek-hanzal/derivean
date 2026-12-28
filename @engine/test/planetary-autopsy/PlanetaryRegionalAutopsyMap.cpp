#include "planetary-autopsy/PlanetaryAutopsyMaps.hpp"

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planetary-autopsy/PortableNetworkGraphicsWriter.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <string>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy::detail {

bool exportRegionalZoomHillshadeMap(const surfaceExplorer::PlanetarySurfaceRelief& relief,
                                    const SeedAutopsyReport& report, double planetRadiusMeters,
                                    const std::filesystem::path& outputDirectory, core::WorkQueue* workQueue) {
    constexpr std::uint32_t regionalSide = 384U;
    constexpr double regionalHalfExtentMeters = 128'000.0;
    const double regionalPixelSpacingMeters = (2.0 * regionalHalfExtentMeters) / static_cast<double>(regionalSide);
    const glm::dvec3 centerDirection = glm::normalize(report.threeBandTerrain.mountainPeakDirectionUnit);
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(centerDirection, eastAxis, northAxis);

    std::vector<double> regionalElevations(static_cast<std::size_t>(regionalSide) * regionalSide, 0.0);
    simulation::planetColumns::dispatchDeterministicChunks(
        regionalSide, 16U, workQueue, [&](std::size_t, std::size_t beginRow, std::size_t endRow) noexcept {
            std::uint32_t hintTriangle = surfaceExplorer::invalidDelaunayTriangleHint;
            for (std::size_t rowIndex = beginRow; rowIndex < endRow; ++rowIndex) {
                const double northMeters =
                    regionalHalfExtentMeters - (static_cast<double>(rowIndex) + 0.5) * regionalPixelSpacingMeters;
                for (std::uint32_t columnIndex = 0U; columnIndex < regionalSide; ++columnIndex) {
                    const double eastMeters = -regionalHalfExtentMeters +
                                              (static_cast<double>(columnIndex) + 0.5) * regionalPixelSpacingMeters;
                    const glm::dvec3 direction =
                        glm::normalize(centerDirection + (eastMeters / planetRadiusMeters) * eastAxis +
                                       (northMeters / planetRadiusMeters) * northAxis);
                    double elevationMeters = 0.0;
                    const auto sample = surfaceExplorer::samplePlanetarySurfaceWithHint(
                        relief, direction, hintTriangle, &elevationMeters, nullptr, nullptr, true, nullptr,
                        regionalPixelSpacingMeters);
                    regionalElevations[rowIndex * regionalSide + columnIndex] =
                        sample.oceanSurfaceDecomposition.hasWater
                            ? sample.oceanSurfaceDecomposition.solidBedElevationMeters
                            : elevationMeters;
                }
            }
        });

    const glm::dvec3 lightDirection = glm::normalize(glm::dvec3{-0.58, 0.58, 0.57});
    std::vector<std::uint8_t> regionalHillshadePixels(static_cast<std::size_t>(regionalSide) * regionalSide, 0U);
    for (std::uint32_t rowIndex = 0U; rowIndex < regionalSide; ++rowIndex) {
        const std::uint32_t northRow = rowIndex > 0U ? (rowIndex - 1U) : 0U;
        const std::uint32_t southRow = rowIndex + 1U < regionalSide ? (rowIndex + 1U) : (regionalSide - 1U);
        for (std::uint32_t columnIndex = 0U; columnIndex < regionalSide; ++columnIndex) {
            const std::uint32_t westColumn = columnIndex > 0U ? (columnIndex - 1U) : 0U;
            const std::uint32_t eastColumn = columnIndex + 1U < regionalSide ? (columnIndex + 1U) : (regionalSide - 1U);
            const double slopeEast =
                (regionalElevations[static_cast<std::size_t>(rowIndex) * regionalSide + eastColumn] -
                 regionalElevations[static_cast<std::size_t>(rowIndex) * regionalSide + westColumn]) /
                (2.0 * regionalPixelSpacingMeters);
            const double slopeNorth =
                (regionalElevations[static_cast<std::size_t>(northRow) * regionalSide + columnIndex] -
                 regionalElevations[static_cast<std::size_t>(southRow) * regionalSide + columnIndex]) /
                (2.0 * regionalPixelSpacingMeters);
            const glm::dvec3 normal = glm::normalize(glm::dvec3{-slopeEast * 2.0, -slopeNorth * 2.0, 1.0});
            const double shade =
                std::clamp(0.14 + 0.86 * std::clamp(glm::dot(normal, lightDirection), 0.0, 1.0), 0.0, 1.0);
            regionalHillshadePixels[static_cast<std::size_t>(rowIndex) * regionalSide + columnIndex] =
                static_cast<std::uint8_t>(std::clamp(std::lround(shade * 255.0), 0L, 255L));
        }
    }

    const std::string fileName = "seed_" + std::to_string(report.seed) + "_regional_zoom_hillshade.png";
    return writeGrayscalePortableNetworkGraphics(outputDirectory / fileName, regionalSide, regionalSide,
                                                 regionalHillshadePixels);
}

} // namespace derivean::engine::test::planetaryAutopsy::detail
