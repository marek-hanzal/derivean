#include "SphereSurfaceTopologyTests.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "surface/geometry/constant/SphereSurfaceFaceTransitions.hpp"
#include "surface/geometry/fn/LocateSphereSurfaceCell.hpp"
#include "surface/geometry/fn/SphereSurfaceGrid.hpp"
#include "surface/geometry/fn/SphereSurfaceTopology.hpp"
#include "surface/geometry/fn/SphereSurfaceTileAddress.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <tuple>

namespace derivean::simulation::test {
namespace {

using namespace surface;

constexpr std::array sides{SphereSurfaceFaceSide::MinimumU, SphereSurfaceFaceSide::MaximumU,
    SphereSurfaceFaceSide::MinimumV, SphereSurfaceFaceSide::MaximumV};

SphereSurfaceFaceCoordinate sidePoint(
    std::uint32_t faceIndex, SphereSurfaceFaceSide side, std::uint64_t along, std::uint64_t inward,
    std::uint64_t lastCoordinate
) {
    switch (side) {
    case SphereSurfaceFaceSide::MinimumU: return {inward, along, faceIndex};
    case SphereSurfaceFaceSide::MaximumU: return {lastCoordinate - inward, along, faceIndex};
    case SphereSurfaceFaceSide::MinimumV: return {along, inward, faceIndex};
    case SphereSurfaceFaceSide::MaximumV: return {along, lastCoordinate - inward, faceIndex};
    }
    std::abort();
}

using CoordinateIdentity = std::tuple<std::uint32_t, std::uint64_t, std::uint64_t>;

CoordinateIdentity identity(SphereSurfaceFaceCoordinate coordinate) {
    return {coordinate.cubeFaceIndex, coordinate.coordinateU, coordinate.coordinateV};
}

bool verifySeams(std::uint64_t width) {
    std::set<std::pair<std::uint32_t, std::uint32_t>> seamFaces;
    std::map<CoordinateIdentity, std::set<CoordinateIdentity>> cornerCells;
    bool passed = true;
    for (std::uint32_t face = 0; face < 6; ++face) {
        for (const auto side : sides) {
            const auto transition = kSphereSurfaceFaceTransitions[face][static_cast<std::size_t>(side)];
            seamFaces.emplace(std::min(face, transition.cubeFaceIndex), std::max(face, transition.cubeFaceIndex));
            for (const std::uint64_t along : {std::uint64_t{0}, width / 2, width - 1}) {
                const auto sourceFirst = sidePoint(face, side, along, 0, width);
                const auto sourceSecond = sidePoint(face, side, along + 1, 0, width);
                const auto targetAlong = transition.reverseAlongSide ? width - along : along;
                const auto targetFirst = sidePoint(transition.cubeFaceIndex, transition.incidentSide, targetAlong, 0, width);
                const auto targetSecond = sidePoint(transition.cubeFaceIndex, transition.incidentSide,
                    transition.reverseAlongSide ? targetAlong - 1 : targetAlong + 1, 0, width);
                const auto edge = canonicalSphereSurfaceEdge(sourceFirst, sourceSecond, width);
                const auto targetEdge = canonicalSphereSurfaceEdge(targetSecond, targetFirst, width);
                const auto cells = edge ? sphereSurfaceEdgeCells(*edge, width) : std::nullopt;
                const auto firstVertex = canonicalSphereSurfaceVertex(sourceFirst, width);
                const auto secondVertex = canonicalSphereSurfaceVertex(sourceSecond, width);
                passed &= edge && edge == targetEdge && cells && (*cells)[0].cubeFaceIndex == std::min(face, transition.cubeFaceIndex)
                    && (*cells)[1].cubeFaceIndex == std::max(face, transition.cubeFaceIndex)
                    && firstVertex && firstVertex == canonicalSphereSurfaceVertex(targetFirst, width)
                    && secondVertex && secondVertex == canonicalSphereSurfaceVertex(targetSecond, width);
                if (cells && firstVertex && secondVertex && (along == 0 || along + 1 == width)) {
                    const auto corner = along == 0 ? *firstVertex : *secondVertex;
                    auto& incidentCells = cornerCells[identity(corner)];
                    incidentCells.insert(identity((*cells)[0]));
                    incidentCells.insert(identity((*cells)[1]));
                }
                for (std::uint64_t ring = 0; ring < 2; ++ring) {
                    const auto otherCell = crossSphereSurfaceCellRing(face, side, along, ring, width);
                    const auto mappedAlong = transition.reverseAlongSide ? width - 1 - along : along;
                    const auto expected = sidePoint(transition.cubeFaceIndex, transition.incidentSide, mappedAlong, ring, width - 1);
                    const auto original = sidePoint(face, side, along, ring, width - 1);
                    const auto returned = crossSphereSurfaceCellRing(
                        transition.cubeFaceIndex, transition.incidentSide, mappedAlong, ring, width);
                    passed &= otherCell == expected && returned == original;
                    if (ring == 0 && cells) {
                        passed &= ((*cells)[0] == original && (*cells)[1] == expected) ||
                                  ((*cells)[1] == original && (*cells)[0] == expected);
                    }
                }
            }
        }
        const SphereSurfaceFaceCoordinate start{width / 2, width / 2, face};
        const SphereSurfaceFaceCoordinate finish{start.coordinateU + 1, start.coordinateV, face};
        const auto edge = canonicalSphereSurfaceEdge(finish, start, width);
        const auto cells = edge ? sphereSurfaceEdgeCells(*edge, width) : std::nullopt;
        passed &= edge && *edge == SphereSurfaceEdge{start, finish} && cells &&
            (*cells)[0] == SphereSurfaceFaceCoordinate{start.coordinateU, start.coordinateV - 1, face} && (*cells)[1] == start;
    }
    for (const auto& [corner, incidentCells] : cornerCells) {
        passed &= incidentCells.size() == 3 && std::get<0>(corner) == std::get<0>(*incidentCells.begin());
    }
    return passed && seamFaces.size() == 12 && cornerCells.size() == 8;
}

bool verifyTileSamples() {
    constexpr auto tiles = kSphereSurfaceMaximumTilesPerFace;
    constexpr auto lastTile = tiles - 1;
    constexpr auto width = 1ULL << 32;
    const auto corner = sphereSurfaceVertexTileSample({0, width, 1}, tiles);
    const auto cell = sphereSurfaceCellTileSample({width - 1, width - 1, 0}, tiles);
    const auto internalEdge = sphereSurfaceEdgeTileSamples({{64, 64, 0}, {65, 64, 0}}, tiles);
    const auto alignedSeam = sphereSurfaceEdgeTileSamples({{0, width, 1}, {0, width - 1, 1}}, tiles);
    return corner && corner->key == SphereSurfaceTileKey{lastTile, lastTile, 0} &&
        corner->halfCellCoordinateU == 128 && corner->halfCellCoordinateV == 128 &&
        cell && cell->key == corner->key && cell->halfCellCoordinateU == 127 && cell->halfCellCoordinateV == 127 &&
        internalEdge && (*internalEdge)[0].key == SphereSurfaceTileKey{1, 0, 0} &&
        (*internalEdge)[0].halfCellCoordinateU == 0 && (*internalEdge)[0].halfCellCoordinateV == 128 &&
        (*internalEdge)[1].halfCellCoordinateU == 2 && (*internalEdge)[1].key == (*internalEdge)[0].key &&
        alignedSeam && (*alignedSeam)[0].key == corner->key && (*alignedSeam)[1].key == corner->key &&
        (*alignedSeam)[0].halfCellCoordinateU == 128 && (*alignedSeam)[0].halfCellCoordinateV == 126 &&
        (*alignedSeam)[1].halfCellCoordinateU == 128 && (*alignedSeam)[1].halfCellCoordinateV == 128 &&
        !sphereSurfaceCellTileSample({width, width, 0}, tiles);
}

bool verifyTileKeysAndInverse() {
    constexpr std::uint32_t largest = kSphereSurfaceMaximumTilesPerFace;
    constexpr std::uint32_t earth = 1U << 20;
    constexpr std::uint64_t furthestCell = std::uint64_t{earth} * kSphereSurfaceCellsPerTile - 1;
    bool passed = computeSphereSurfaceTilesPerFace(6371000.0) == earth &&
        computeSphereSurfaceTilesPerFace(std::numeric_limits<double>::max()) == largest &&
        computeSphereSurfaceTilesPerFace(std::numeric_limits<double>::denorm_min()) == kSphereSurfaceMinimumTilesPerFace &&
        !computeSphereSurfaceTilesPerFace(-1.0) && !computeSphereSurfaceTilesPerFace(std::numeric_limits<double>::infinity());
    for (const std::uint32_t tiles : {kSphereSurfaceMinimumTilesPerFace, earth, largest}) {
        const auto middle = (std::uint64_t{tiles} * kSphereSurfaceCellsPerTile) / 2;
        for (const double offset : {-1e-12, -1e-13, 1e-13, 1e-12}) {
            const auto cell = locateSphereSurfaceCell({1.0, 0.0, -std::tan(offset)}, tiles);
            passed &= cell == SphereSurfaceFaceCoordinate{middle - (offset == -1e-12), middle, 0};
        }
    }
    std::set<std::uint64_t> codes;
    for (std::uint32_t face = 0; face < 6; ++face) {
        for (const std::uint32_t coordinateU : {0U, 1U, largest - 1}) {
            for (const std::uint32_t coordinateV : {0U, 1U, largest - 1}) {
                const SphereSurfaceTileKey key{coordinateU, coordinateV, face};
                const auto code = encodeSphereSurfaceTileKey(key, largest);
                passed &= code && codes.insert(*code).second && decodeSphereSurfaceTileKey(*code, largest) == key;
            }
        }
    }
    return passed && !encodeSphereSurfaceTileKey({largest, 0, 0}, largest)
        && !encodeSphereSurfaceTileKey({0, 0, 6}, largest)
        && !encodeSphereSurfaceTileKey({0, 0, 5}, 24)
        && !decodeSphereSurfaceTileKey(1ULL << 63U, largest)
        && !decodeSphereSurfaceTileKey(earth, earth)
        && locateSphereSurfaceCell({1.0, 1.0, -1.0}, earth) == SphereSurfaceFaceCoordinate{furthestCell, furthestCell, 0}
        && locateSphereSurfaceCell({0.0, 0.0, -1.0}, earth)->cubeFaceIndex == 1
        && locateSphereSurfaceCell({0.0, 0.0, 1.0}, earth)->cubeFaceIndex == 3
        && !locateSphereSurfaceCell({}, earth);
}

bool verifyInverseLocation(
    const char* fixture, const math::Vector3Double& direction, std::uint32_t tiles,
    SphereSurfaceFaceCoordinate expected, int scaleExponent = 0
) {
    const auto located = locateSphereSurfaceCell(math::scaleVector(direction, std::ldexp(1.0, scaleExponent)), tiles);
    if (located == expected) {
        return true;
    }
    std::printf("Inverse location (%s, %u tiles per face, scale 2^%d): ",
        fixture, tiles, scaleExponent);
    if (located) {
        std::printf("got (%u, %llu, %llu), ", located->cubeFaceIndex,
            static_cast<unsigned long long>(located->coordinateU), static_cast<unsigned long long>(located->coordinateV));
    } else {
        std::printf("no cell, ");
    }
    std::printf("expected (%u, %llu, %llu)\n", expected.cubeFaceIndex,
        static_cast<unsigned long long>(expected.coordinateU), static_cast<unsigned long long>(expected.coordinateV));
    return false;
}

bool verifyInverseSeams() {
    constexpr double seamAngle = std::numbers::pi / 4.0;
    const double seamTangent = std::tan(seamAngle);
    const auto positiveXChart = math::normalizeVector({1.0, 0.0, -seamTangent});
    const auto negativeZChart = math::normalizeVector({seamTangent, 0.0, -1.0});
    const auto corner = math::normalizeVector({seamTangent, 1.0, seamTangent});
    const auto directWest = math::normalizeVector({-1.0, 0.0, 1.0});
    const auto geographicWest = sphere::computeDirectionFromGeographicDegrees(0.0, -135.0);
    // On PositiveX, V lies within the snapping band below pi/8. Using the
    // stronger NegativeZ normal in the denominator would move V outside it.
    const math::Vector3Double roundedSeam{1.0, std::tan(seamAngle / 2.0 - 1.5e-13), -std::tan(seamAngle + 2.0e-13)};
    const math::Vector3Double outsideSeamBand{1.0, 0.0, -std::tan(seamAngle + 3.0e-13)};

    bool passed = true;
    for (const auto tiles : {kSphereSurfaceMinimumTilesPerFace, 1U << 20, kSphereSurfaceMaximumTilesPerFace}) {
        const auto width = std::uint64_t{tiles} * kSphereSurfaceCellsPerTile;
        const auto middle = width / 2;
        const auto last = width - 1;
        for (const int scaleExponent : {0, -1023, 1000}) {
            passed &= verifyInverseLocation("PositiveX chart seam", positiveXChart, tiles, {last, middle, 0}, scaleExponent);
            passed &= verifyInverseLocation("NegativeZ chart seam", negativeZChart, tiles, {last, middle, 0}, scaleExponent);
            passed &= verifyInverseLocation("chart corner", corner, tiles, {0, last, 0}, scaleExponent);
            passed &= verifyInverseLocation("direct west seam", directWest, tiles, {last, middle, 2}, scaleExponent);
            passed &= verifyInverseLocation("geographic west seam", geographicWest, tiles, {last, middle, 2}, scaleExponent);
            passed &= verifyInverseLocation("selected face denominator", roundedSeam, tiles, {last, 3 * width / 4, 0}, scaleExponent);
            passed &= verifyInverseLocation("outside seam band", outsideSeamBand, tiles, {0, middle, 1}, scaleExponent);
        }

        const double halfCellAngle = seamAngle / static_cast<double>(width);
        const double outerCellTangent = std::tan(seamAngle - halfCellAngle);
        const double middleCellTangent = std::tan(halfCellAngle);
        passed &= verifyInverseLocation("PositiveX outer center", {1.0, middleCellTangent, -outerCellTangent}, tiles, {last, middle, 0});
        passed &= verifyInverseLocation("NegativeZ outer center", {outerCellTangent, middleCellTangent, -1.0}, tiles, {0, middle, 1});
        passed &= verifyInverseLocation("NegativeX outer center", {-1.0, middleCellTangent, outerCellTangent}, tiles, {last, middle, 2});
        passed &= verifyInverseLocation("PositiveZ outer center", {-outerCellTangent, middleCellTangent, 1.0}, tiles, {0, middle, 3});
    }
    return passed;
}

} // namespace

int runSphereSurfaceTopologyTests() {
    const bool seams = verifySeams(1024) && verifySeams(1ULL << 32);
    const bool keys = verifyTileKeysAndInverse() && verifyTileSamples();
    const bool inverseSeams = verifyInverseSeams();
    std::printf("Sphere surface topology: 12 seams, 8 corners, two rings and key bounds: %s\n", seams && keys ? "PASS" : "FAIL");
    std::printf("Sphere surface inverse: rounded seams, corner, outer cell centers and direction scales at L4/L20/L26: %s\n",
        inverseSeams ? "PASS" : "FAIL");
    return static_cast<int>(!seams) + static_cast<int>(!keys) + static_cast<int>(!inverseSeams);
}

} // namespace derivean::simulation::test
