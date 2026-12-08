#include "GeometryProbeFixtures.hpp"
#include "AnalyticSphereSurfaceFixture.hpp"

#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cstdio>

namespace derivean::application::test {
namespace {

GeometryProbe makeDelaunayProbe(std::uint32_t triangleIndex, simulation::math::Vector3Double direction) {
    GeometryProbe probe{};
    probe.otherCoordinateAndModes[2] = 1;
    probe.triangleIndex = triangleIndex;
    const std::array coordinates{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    for (std::size_t index = 0; index < coordinates.size(); ++index) {
        const auto words = engine::gpu::splitGpuDoubleSingle(coordinates[index]);
        probe.directionHigh[index] = words[0];
        probe.directionLow[index] = words[1];
    }
    return probe;
}

} // namespace

bool verifyPlanetDelaunayWeights(
    const engine::world::SimulationWorldState& world, const render::device::GraphicsDevice& graphicsDevice,
    SDL_GPUBuffer* topology, const char* shaderPath
) {
    using namespace simulation::math;
    const auto& grid = world.planetGrid;
    std::vector<GeometryProbe> probes;
    std::vector<std::array<double, 3>> expectedWeights;
    for (std::uint32_t triangleIndex = 0; triangleIndex < grid.triangles.size(); triangleIndex += 37) {
        const auto& vertices = grid.triangles[triangleIndex].vertexIndices;
        Vector3Double point{0.0, 0.0, 0.0};
        constexpr std::array interiorWeights{0.11, 0.67, 0.22};
        for (std::size_t corner = 0; corner < 3; ++corner) {
            const auto direction = grid.cellDirections[vertices[corner]];
            point = addVectors(point, scaleVector(direction, interiorWeights[corner]));
            std::array vertexWeights{0.0, 0.0, 0.0};
            vertexWeights[corner] = 1.0;
            probes.push_back(makeDelaunayProbe(triangleIndex, direction));
            expectedWeights.push_back(vertexWeights);
        }
        probes.push_back(makeDelaunayProbe(triangleIndex, normalizeVector(point)));
        expectedWeights.push_back(interiorWeights);
    }
    const auto chartProbeStart = probes.size();
    for (std::uint32_t faceIndex = 0; faceIndex < 6; ++faceIndex) {
        for (const auto tileCoordinate : {0U, 783411U, kEarthTilesPerFace - 1}) {
            const simulation::surface::SphereSurfaceTileKey key{tileCoordinate, kEarthTilesPerFace - 1, faceIndex};
            const auto direction = fixtureEarthFixedDirection(key, kEarthTilesPerFace, 126, 128);
            const auto location = simulation::sphere::locateDelaunayBarycentric(grid, direction);
            auto probe = makeGeometryProbe(key, kEarthTilesPerFace, {126, 128, 0, 0});
            probe.triangleIndex = location.triangleIndex;
            probe.otherCoordinateAndModes[2] = 2;
            probes.push_back(probe);
            expectedWeights.push_back(location.barycentricWeights);
        }
    }

    const auto results = dispatchGeometryProbes(graphicsDevice, topology, probes, shaderPath);
    if (results.size() != probes.size()) {
        return false;
    }
    bool passed = true;
    double vertexError = 0.0;
    double chartError = 0.0;
    double interiorError = 0.0;
    double heightErrorMeters = 0.0;
    double worstPositionError = 0.0;
    for (std::size_t index = 0; index < results.size(); ++index) {
        const auto& result = results[index];
        const auto& cells = grid.triangles[probes[index].triangleIndex].vertexIndices;
        double heightError = 0.0;
        Vector3Double positionError{0.0, 0.0, 0.0};
        constexpr std::array elevationsMeters{0.0, 1000.0, 375.0};
        for (std::size_t corner = 0; corner < 3; ++corner) {
            const double weight = readSplit(result.firstTangent[corner], result.secondTangent[corner]);
            const double delta = weight - expectedWeights[index][corner];
            const double error = std::abs(delta);
            passed &= std::isfinite(weight) && result.cellIndices[corner] == cells[corner];
            heightError += delta * elevationsMeters[corner];
            positionError = addVectors(positionError, scaleVector(grid.cellDirections[cells[corner]], delta));
            if (index >= chartProbeStart) {
                chartError = std::max(chartError, error);
            } else if (index % 4 == 3) {
                interiorError = std::max(interiorError, error);
            } else {
                vertexError = std::max(vertexError, error);
            }
        }
        worstPositionError = std::max(worstPositionError, computeVectorLength(positionError));
        heightErrorMeters = std::max(heightErrorMeters, std::abs(heightError));
    }
    passed &= vertexError < 1e-10 && interiorError < 1e-10 && chartError < 1e-10 &&
        heightErrorMeters < 1e-7 && worstPositionError < 1e-13;
    std::printf("SCVT %.0f km / 1000 m slope: %zu probes, vertex weight %.3g, interior %.3g, projected %.3g, "
        "vertex-position reconstruction %.3g radius, height %.3g m: %s\n",
        grid.targetCellSpacingKilometers, results.size(), vertexError, interiorError, chartError, worstPositionError, heightErrorMeters,
        passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
