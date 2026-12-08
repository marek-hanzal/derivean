#include "GeometryProbeFixtures.hpp"
#include "AnalyticSphereSurfaceFixture.hpp"

#include "surface/geometry/fn/LocateSphereSurfaceCell.hpp"

#include <algorithm>
#include <cstdio>

namespace derivean::application::test {
namespace {

double rectangularSolidAnglePrimitive(double angleU, double angleV) {
    const double tangentU = std::tan(angleU);
    const double tangentV = std::tan(angleV);
    return std::atan2(tangentU * tangentV, std::sqrt(1.0 + tangentU * tangentU + tangentV * tangentV));
}

simulation::math::Vector3Double readVector(const std::array<float, 4>& words) {
    return {words[0], words[1], words[2]};
}

} // namespace

bool verifySphereSurfaceMetric(
    const render::device::GraphicsDevice& graphicsDevice, SDL_GPUBuffer* topology, const char* shaderPath
) {
    using namespace simulation::math;
    constexpr std::uint32_t coarseTiles = 16;
    constexpr std::uint32_t coarseProbeCount = 6 * coarseTiles * coarseTiles;
    std::vector<GeometryProbe> probes;
    std::vector<double> coarseAreas;
    for (std::uint32_t faceIndex = 0; faceIndex < 6; ++faceIndex) {
        for (std::uint32_t tileV = 0; tileV < coarseTiles; ++tileV) {
            for (std::uint32_t tileU = 0; tileU < coarseTiles; ++tileU) {
                probes.push_back(makeGeometryProbe({tileU, tileV, faceIndex}, coarseTiles, {0, 0, 128, 128}));
                const auto lowerU = fixtureFaceAngle(tileU, 0, coarseTiles);
                const auto lowerV = fixtureFaceAngle(tileV, 0, coarseTiles);
                const auto upperU = fixtureFaceAngle(tileU, 128, coarseTiles);
                const auto upperV = fixtureFaceAngle(tileV, 128, coarseTiles);
                coarseAreas.push_back(kEarthRadiusMeters * kEarthRadiusMeters * (
                    rectangularSolidAnglePrimitive(upperU, upperV) - rectangularSolidAnglePrimitive(upperU, lowerV)
                    - rectangularSolidAnglePrimitive(lowerU, upperV) + rectangularSolidAnglePrimitive(lowerU, lowerV)));
            }
        }
    }

    for (const std::uint32_t tiles : {kEarthTilesPerFace, 1U << 26U}) {
        for (std::uint32_t faceIndex = 0; faceIndex < 6; ++faceIndex) {
            probes.push_back(makeGeometryProbe({tiles / 2, tiles / 2, faceIndex}, tiles, {0, 0, 2, 2}));
            probes.push_back(makeGeometryProbe({tiles - 1, tiles / 2, faceIndex}, tiles, {126, 0, 128, 2}));
            probes.push_back(makeGeometryProbe({tiles - 1, tiles - 1, faceIndex}, tiles, {126, 126, 128, 128}));
        }
    }
    const auto results = dispatchGeometryProbes(graphicsDevice, topology, std::move(probes), shaderPath);
    if (results.size() != coarseProbeCount + 36) {
        return false;
    }

    bool passed = true;
    double totalArea = 0.0;
    double worstCoarseError = 0.0;
    for (std::size_t sampleIndex = 0; sampleIndex < coarseProbeCount; ++sampleIndex) {
        const auto& result = results[sampleIndex];
        const double measuredArea = readSplit(result.metric[0], result.metric[1]);
        totalArea += measuredArea;
        worstCoarseError = std::max(worstCoarseError, std::abs(measuredArea / coarseAreas[sampleIndex] - 1.0));
    }
    const double closureError = std::abs(totalArea / (4.0 * std::numbers::pi * kEarthRadiusMeters * kEarthRadiusMeters) - 1.0);
    passed &= closureError < 1e-12 && worstCoarseError < 1e-12;

    double worstFineError = 0.0;
    double worstFrameError = 0.0;
    double worstDirectionError = 0.0;
    std::array<double, 3> earthAreas{};
    std::array<double, 3> earthLengthsU{};
    std::array<double, 3> earthLengthsV{};
    std::size_t resultIndex = coarseProbeCount;
    for (const std::uint32_t tiles : {kEarthTilesPerFace, 1U << 26U}) {
        const double angularWidth = (std::numbers::pi / 2.0) / (64.0 * tiles);
        for (std::uint32_t faceIndex = 0; faceIndex < 6; ++faceIndex) {
            for (std::size_t position = 0; position < earthAreas.size(); ++position) {
                const auto& result = results[resultIndex++];
                const simulation::surface::SphereSurfaceTileKey key{
                    position == 0 ? tiles / 2 : tiles - 1, position == 2 ? tiles - 1 : tiles / 2, faceIndex,
                };
                const auto firstU = position == 0 ? 0U : 126U;
                const auto firstV = position == 2 ? 126U : 0U;
                const auto direction = Vector3Double{
                    readSplit(result.directionHigh[0], result.directionLow[0]),
                    readSplit(result.directionHigh[1], result.directionLow[1]),
                    readSplit(result.directionHigh[2], result.directionLow[2]),
                };
                const auto expectedDirection = fixtureEarthFixedDirection(key, tiles, firstU, firstV);
                const double directionError = computeVectorLength(subtractVectors(direction, expectedDirection));
                worstDirectionError = std::max(worstDirectionError, directionError);
                passed &= directionError < 1e-13;
                const auto centerDirection = fixtureEarthFixedDirection(key, tiles, firstU + 1, firstV + 1);
                const auto centerAddress = simulation::surface::locateSphereSurfaceCell(centerDirection, tiles);
                passed &= centerAddress == simulation::surface::SphereSurfaceFaceCoordinate{
                    std::uint64_t{key.tileCoordinateU} * 64U + firstU / 2U,
                    std::uint64_t{key.tileCoordinateV} * 64U + firstV / 2U, faceIndex,
                };
                const auto firstTangent = readVector(result.firstTangent);
                const auto secondTangent = readVector(result.secondTangent);
                const auto frameError = computeVectorLength(subtractVectors(computeCrossProduct(firstTangent, secondTangent), direction));
                const auto edgeNormal = readVector(result.edgeNormal);
                const auto& face = simulation::surface::kSphereSurfaceFaceFrames[faceIndex];
                const auto expectedNormal = normalizeVector(subtractVectors(face[1],
                    scaleVector(face[0], std::tan(fixtureFaceAngle(key.tileCoordinateU, firstU, tiles)))));
                const double normalError = computeVectorLength(subtractVectors(edgeNormal, expectedNormal));
                worstFrameError = std::max({worstFrameError, frameError, normalError});
                passed &= frameError < 5e-7 && normalError < 5e-7;

                const double middleU = std::tan(fixtureFaceAngle(key.tileCoordinateU, firstU + 1, tiles));
                const double middleV = std::tan(fixtureFaceAngle(key.tileCoordinateV, firstV + 1, tiles));
                const double squaredScale = 1.0 + middleU * middleU + middleV * middleV;
                // The exact chart Jacobian at the midpoint. The integrated midpoint error is O(angularWidth^2).
                const double expectedArea = std::pow(kEarthRadiusMeters * angularWidth, 2) *
                    (1.0 + middleU * middleU) * (1.0 + middleV * middleV) / std::pow(squaredScale, 1.5);
                const double lowU = std::tan(fixtureFaceAngle(key.tileCoordinateU, firstU, tiles));
                const double lowV = std::tan(fixtureFaceAngle(key.tileCoordinateV, firstV, tiles));
                const double expectedArcU = kEarthRadiusMeters * angularWidth *
                    (1.0 + middleU * middleU) * std::sqrt(1.0 + lowV * lowV) / (1.0 + middleU * middleU + lowV * lowV);
                const double expectedArcV = kEarthRadiusMeters * angularWidth *
                    (1.0 + middleV * middleV) * std::sqrt(1.0 + lowU * lowU) / (1.0 + middleV * middleV + lowU * lowU);
                const double area = readSplit(result.metric[0], result.metric[1]);
                const double arcU = readSplit(result.metric[2], result.metric[3]);
                const double arcV = readSplit(result.secondLengthAndTransport[0], result.secondLengthAndTransport[1]);
                const double fineError = std::max({
                    std::abs(area / expectedArea - 1.0), std::abs(arcU / expectedArcU - 1.0),
                    std::abs(arcV / expectedArcV - 1.0),
                });
                passed &= std::isfinite(area) && std::isfinite(arcU) && std::isfinite(arcV) && fineError < 1e-11;
                worstFineError = std::max(worstFineError, fineError);
                if (tiles == kEarthTilesPerFace && faceIndex == 0) {
                    earthAreas[position] = area;
                    earthLengthsU[position] = arcU;
                    earthLengthsV[position] = arcV;
                }
            }
        }
    }
    std::printf("Metal/DXIL metric contract: area closure %.3g, coarse individual %.3g, fine local %.3g, direction %.3g, frame %.3g\n",
        closureError, worstCoarseError, worstFineError, worstDirectionError, worstFrameError);
    std::printf("Earth center/edge/corner area (m^2): %.10f / %.10f / %.10f; U/V arcs (m): "
        "%.10f/%.10f / %.10f/%.10f / %.10f/%.10f: %s\n",
        earthAreas[0], earthAreas[1], earthAreas[2], earthLengthsU[0], earthLengthsV[0],
        earthLengthsU[1], earthLengthsV[1], earthLengthsU[2], earthLengthsV[2], passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
