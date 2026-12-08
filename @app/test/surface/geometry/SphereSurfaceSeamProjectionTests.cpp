#include "GeometryProbeFixtures.hpp"
#include "AnalyticSphereSurfaceFixture.hpp"

#include "surface/geometry/constant/SphereSurfaceFaceTransitions.hpp"
#include "surface/geometry/fn/LocateSphereSurfaceCell.hpp"
#include "surface/geometry/fn/SphereSurfaceTopology.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>

namespace derivean::application::test {
namespace {

using simulation::surface::SphereSurfaceFaceSide;
using simulation::surface::SphereSurfaceFaceCoordinate;
using simulation::surface::SphereSurfaceFaceTransition;

GeometryProbe makeBoundaryProbe(
    std::uint32_t faceIndex, SphereSurfaceFaceSide side, std::uint32_t alongTile, std::uint32_t alongHalfCell,
    std::uint32_t tilesPerFace
) {
    const std::uint32_t lastTile = tilesPerFace - 1;
    GeometryProbe probe;
    switch (side) {
    case SphereSurfaceFaceSide::MinimumU:
        probe = makeGeometryProbe({0, alongTile, faceIndex}, tilesPerFace, {0, alongHalfCell, 0, 0});
        break;
    case SphereSurfaceFaceSide::MaximumU:
        probe = makeGeometryProbe({lastTile, alongTile, faceIndex}, tilesPerFace, {128, alongHalfCell, 0, 0});
        break;
    case SphereSurfaceFaceSide::MinimumV:
        probe = makeGeometryProbe({alongTile, 0, faceIndex}, tilesPerFace, {alongHalfCell, 0, 0, 0});
        break;
    case SphereSurfaceFaceSide::MaximumV:
        probe = makeGeometryProbe({alongTile, lastTile, faceIndex}, tilesPerFace, {alongHalfCell, 128, 0, 0});
        break;
    }
    probe.otherCoordinateAndModes[2] = 3;
    return probe;
}

SphereSurfaceFaceCoordinate boundaryCoordinate(
    std::uint32_t faceIndex, SphereSurfaceFaceSide side, std::uint64_t along, std::uint64_t width
) {
    switch (side) {
    case SphereSurfaceFaceSide::MinimumU: return {0, along, faceIndex};
    case SphereSurfaceFaceSide::MaximumU: return {width, along, faceIndex};
    case SphereSurfaceFaceSide::MinimumV: return {along, 0, faceIndex};
    case SphereSurfaceFaceSide::MaximumV: return {along, width, faceIndex};
    }
    std::abort();
}

SphereSurfaceFaceCoordinate expectedSeamCell(
    std::uint32_t faceIndex, SphereSurfaceFaceSide side, const SphereSurfaceFaceTransition& transition,
    std::uint32_t tileAlong, std::uint32_t halfCellAlong, std::uint32_t tilesPerFace
) {
    const std::uint64_t width = std::uint64_t{tilesPerFace} * simulation::surface::kSphereSurfaceCellsPerTile;
    const std::uint64_t along = std::uint64_t{tileAlong} * kLocalHalfCellWidth + halfCellAlong;
    auto coordinate = boundaryCoordinate(faceIndex, side, along / 2, width);
    if (along == 0 || along == 2 * width) {
        coordinate = simulation::surface::canonicalSphereSurfaceVertex(coordinate, width).value();
    } else if (transition.cubeFaceIndex < faceIndex) {
        const auto mapped = transition.reverseAlongSide ? 2 * width - along : along;
        coordinate = boundaryCoordinate(transition.cubeFaceIndex, transition.incidentSide, mapped / 2, width);
    }
    return {std::min(coordinate.coordinateU, width - 1), std::min(coordinate.coordinateV, width - 1), coordinate.cubeFaceIndex};
}

simulation::math::Vector3Double readDirection(const GeometryProbeResult& result) {
    return {
        readSplit(result.directionHigh[0], result.directionLow[0]),
        readSplit(result.directionHigh[1], result.directionLow[1]),
        readSplit(result.directionHigh[2], result.directionLow[2]),
    };
}

} // namespace

bool verifySphereSurfaceSeamProjection(
    const render::device::GraphicsDevice& graphicsDevice, SDL_GPUBuffer* topology, const char* shaderPath
) {
    constexpr auto lastTile = kEarthTilesPerFace - 1;
    std::vector<GeometryProbe> probes;
    std::vector<std::pair<std::uint32_t, SphereSurfaceFaceCoordinate>> expectedCells;
    for (std::uint32_t tiles = simulation::surface::kSphereSurfaceMinimumTilesPerFace;
         tiles <= simulation::surface::kSphereSurfaceMaximumTilesPerFace; tiles *= 2) {
        const auto firstMiddleTile = tiles / 2 - 1;
        const auto lastFaceTile = tiles - 1;
        for (std::uint32_t faceIndex = 0; faceIndex < 6; ++faceIndex) {
            for (std::uint32_t sideIndex = 0; sideIndex < 4; ++sideIndex) {
                const auto side = static_cast<SphereSurfaceFaceSide>(sideIndex);
                const auto& transition = simulation::surface::kSphereSurfaceFaceTransitions[faceIndex][sideIndex];
                for (const auto alongTile : {0U, lastFaceTile, firstMiddleTile, tiles / 3}) {
                    for (const auto alongHalfCell : {0U, 1U, 22U, 63U, 64U, 127U, 128U}) {
                        probes.push_back(makeBoundaryProbe(faceIndex, side, alongTile, alongHalfCell, tiles));
                        probes.push_back(makeBoundaryProbe(transition.cubeFaceIndex, transition.incidentSide,
                            transition.reverseAlongSide ? lastFaceTile - alongTile : alongTile,
                            transition.reverseAlongSide ? kLocalHalfCellWidth - alongHalfCell : alongHalfCell, tiles));
                        expectedCells.emplace_back(tiles, expectedSeamCell(faceIndex, side, transition, alongTile, alongHalfCell, tiles));
                    }
                }
            }

            // Opposite tile anchors on the same face represent the same tile-local lattice line.
            const auto alongTile = tiles / 3;
            const auto middleCell = std::uint64_t{tiles / 2} * simulation::surface::kSphereSurfaceCellsPerTile;
            for (const auto alongHalfCell : {0U, 1U, 22U, 63U, 64U, 127U, 128U}) {
                const auto alongCell = std::uint64_t{alongTile} * simulation::surface::kSphereSurfaceCellsPerTile + alongHalfCell / 2;
                probes.push_back(makeGeometryProbe({firstMiddleTile, alongTile, faceIndex}, tiles, {128, alongHalfCell, 0, 0}));
                probes.back().otherCoordinateAndModes[2] = 3;
                probes.push_back(makeGeometryProbe({firstMiddleTile + 1, alongTile, faceIndex}, tiles, {0, alongHalfCell, 0, 0}));
                probes.back().otherCoordinateAndModes[2] = 3;
                expectedCells.emplace_back(tiles, SphereSurfaceFaceCoordinate{middleCell, alongCell, faceIndex});

                probes.push_back(makeGeometryProbe({alongTile, firstMiddleTile, faceIndex}, tiles, {alongHalfCell, 128, 0, 0}));
                probes.back().otherCoordinateAndModes[2] = 3;
                probes.push_back(makeGeometryProbe({alongTile, firstMiddleTile + 1, faceIndex}, tiles, {alongHalfCell, 0, 0, 0}));
                probes.back().otherCoordinateAndModes[2] = 3;
                expectedCells.emplace_back(tiles, SphereSurfaceFaceCoordinate{alongCell, middleCell, faceIndex});
            }
        }
    }
    const auto rotationStart = probes.size();
    for (const auto& [tileV, halfCellV] : {
        std::pair{kEarthTilesPerFace / 2, 0U}, std::pair{lastTile, 126U}, std::pair{0U, 0U},
    }) {
        auto probe = makeGeometryProbe({lastTile, tileV, 0}, kEarthTilesPerFace, {128, halfCellV, 128, halfCellV + 2});
        probe.otherTile = engine::gpu::buildGpuSphereSurfaceTile({0, tileV, 1}, kEarthTilesPerFace).value();
        // Nonzero mode flag requests the rotation of the two face bases into one canonical edge frame.
        probe.otherCoordinateAndModes = {0, halfCellV, 0, 1};
        probes.push_back(probe);
        probe.otherCoordinateAndModes = {1, halfCellV + 1, 0, 2};
        probes.push_back(probe);
    }
    const auto resultCount = probes.size();
    const auto results = dispatchGeometryProbes(graphicsDevice, topology, std::move(probes), shaderPath);
    if (results.size() != resultCount) {
        return false;
    }
    bool passed = true;
    double worstSeamError = 0.0;
    std::size_t wrongIdentityCount = 0;
    for (std::size_t index = 0; index < rotationStart; index += 2) {
        const auto first = readDirection(results[index]);
        const auto second = readDirection(results[index + 1]);
        const double error = simulation::math::computeVectorLength(simulation::math::subtractVectors(first, second));
        const auto& [tiles, expected] = expectedCells[index / 2];
        wrongIdentityCount += simulation::surface::locateSphereSurfaceCell(first, tiles) != expected ||
            simulation::surface::locateSphereSurfaceCell(second, tiles) != expected;
        passed &= error < 1e-13;
        worstSeamError = std::max(worstSeamError, error);
    }
    passed &= wrongIdentityCount == 0;

    std::array<double, 6> rotationsDegrees{};
    double worstRotationError = 0.0;
    for (std::size_t index = 0; index < rotationsDegrees.size(); ++index) {
        const auto& result = results[rotationStart + index];
        const double firstColumnTop = result.secondLengthAndTransport[2];
        const double secondColumnTop = result.secondLengthAndTransport[3];
        const double firstColumnBottom = result.transportSecondRow[0];
        const double secondColumnBottom = result.transportSecondRow[1];
        const double determinant = firstColumnTop * secondColumnBottom - secondColumnTop * firstColumnBottom;
        const double firstLength = std::hypot(firstColumnTop, firstColumnBottom);
        const double secondLength = std::hypot(secondColumnTop, secondColumnBottom);
        const double error = std::max({std::abs(determinant - 1.0), std::abs(firstLength - 1.0), std::abs(secondLength - 1.0)});
        passed &= error < 5e-7;
        worstRotationError = std::max(worstRotationError, error);
        rotationsDegrees[index] = std::atan2(firstColumnBottom, firstColumnTop) * (180.0 / std::numbers::pi);
    }
    passed &= std::abs(rotationsDegrees[0]) < 0.0001 && std::abs(std::abs(rotationsDegrees[2]) - 60.0) < 0.0001 &&
        std::abs(rotationsDegrees[2] + rotationsDegrees[4]) < 0.0001;
    for (std::size_t index = 0; index < rotationsDegrees.size(); index += 2) {
        passed &= std::abs(rotationsDegrees[index] - rotationsDegrees[index + 1]) < 0.0001;
    }
    std::printf("GPU seams/corners and tile joins: %zu pair(s), %zu address mismatch(es), direction error %.3g; "
        "parallel transport SO(2) %.3g, equator/corners %.7f / %.7f / %.7f degrees: %s\n",
        expectedCells.size(), wrongIdentityCount, worstSeamError, worstRotationError,
        rotationsDegrees[0], rotationsDegrees[2], rotationsDegrees[4], passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
