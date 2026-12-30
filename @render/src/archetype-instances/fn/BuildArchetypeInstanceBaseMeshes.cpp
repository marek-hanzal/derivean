#include "archetype-instances/fn/BuildArchetypeInstanceBaseMeshes.hpp"

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/InternalArchetypeBaseMeshGenerators.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::render::archetypeInstances {
namespace {

ArchetypeInstanceMeshRange appendRoundedCobbleMesh(const detail::RoundedCobbleMeshParameters& parameters,
                                                   ArchetypeInstanceMeshLibrary& libraryInOut) {
    std::vector<glm::vec3> unitPositions;
    std::vector<std::array<std::uint32_t, 3U>> triangles;
    detail::buildUnitIcosahedronTopology(unitPositions, triangles);
    detail::subdivideUnitSphereTopologyOnce(unitPositions, triangles);

    const float phaseOffset =
        detail::evaluateDeterministicUnitFloat(parameters.shapeSeed) * (2.0f * std::numbers::pi_v<float>);
    std::vector<glm::vec3> cobblePositions(unitPositions.size());
    for (std::size_t vertexIndex = 0U; vertexIndex < unitPositions.size(); ++vertexIndex) {
        const glm::vec3& direction = unitPositions[vertexIndex];
        const float wavePrimary = std::sin(direction.x * 3.1f + direction.z * 2.4f + phaseOffset);
        const float waveSecondary = std::cos(direction.y * 2.7f - direction.x * 2.1f + phaseOffset * 0.6f);
        const float radialFactor = 1.0f + parameters.harmonicAmplitude * (0.60f * wavePrimary + 0.40f * waveSecondary);
        glm::vec3 position = direction * radialFactor * parameters.aspectScale;
        if (direction.y < parameters.bottomFlattenThreshold) {
            const float excessDrop = parameters.bottomFlattenThreshold - direction.y;
            position.y += excessDrop * 0.28f * parameters.aspectScale.y;
        }
        cobblePositions[vertexIndex] = position;
    }

    float minimumVertical = parameters.embeddedBaseMeters;
    float maximumVertical = 0.4f;
    detail::normalizeAndSeatClosedMeshPositions(cobblePositions, parameters.embeddedBaseMeters, minimumVertical,
                                                maximumVertical);
    const float verticalSpan = std::max(maximumVertical - minimumVertical, 1.0e-4f);
    const glm::vec3 meshCenter{0.0f, 0.5f * (minimumVertical + maximumVertical), 0.0f};

    std::vector<glm::vec3> accumulatedNormals(cobblePositions.size(), glm::vec3{0.0f});
    for (auto& triangle : triangles) {
        const glm::vec3& positionZero = cobblePositions[triangle[0]];
        const glm::vec3& positionOne = cobblePositions[triangle[1]];
        const glm::vec3& positionTwo = cobblePositions[triangle[2]];
        glm::vec3 faceCross = glm::cross(positionOne - positionZero, positionTwo - positionZero);
        const glm::vec3 faceCentroid = (positionZero + positionOne + positionTwo) * (1.0f / 3.0f);
        if (glm::dot(faceCross, faceCentroid - meshCenter) < 0.0f) {
            std::swap(triangle[1], triangle[2]);
            faceCross = -faceCross;
        }
        accumulatedNormals[triangle[0]] += faceCross;
        accumulatedNormals[triangle[1]] += faceCross;
        accumulatedNormals[triangle[2]] += faceCross;
    }

    const std::uint32_t firstVertex = libraryInOut.totalVertexCount;
    const auto firstIndex = static_cast<std::uint32_t>(libraryInOut.triangleIndices.size());
    for (std::size_t vertexIndex = 0U; vertexIndex < cobblePositions.size(); ++vertexIndex) {
        const glm::vec3& position = cobblePositions[vertexIndex];
        const float normalLength = glm::length(accumulatedNormals[vertexIndex]);
        const glm::vec3 unitNormal =
            normalLength > 1.0e-6f ? (accumulatedNormals[vertexIndex] / normalLength) : glm::vec3{0.0f, 1.0f, 0.0f};
        const float heightFraction = std::clamp((position.y - minimumVertical) / verticalSpan, 0.0f, 1.0f);
        const float localAmbientOcclusion =
            0.48f + 0.52f * detail::evaluateSmoothStepFloat(0.0f, 0.60f, heightFraction);
        detail::appendLibraryVertex(libraryInOut, position, unitNormal, heightFraction, localAmbientOcclusion);
    }
    for (const auto& triangle : triangles) {
        libraryInOut.triangleIndices.push_back(static_cast<std::uint16_t>(firstVertex + triangle[0]));
        libraryInOut.triangleIndices.push_back(static_cast<std::uint16_t>(firstVertex + triangle[1]));
        libraryInOut.triangleIndices.push_back(static_cast<std::uint16_t>(firstVertex + triangle[2]));
    }

    const auto indexCount = static_cast<std::uint32_t>(libraryInOut.triangleIndices.size()) - firstIndex;
    libraryInOut.totalTriangleCount += indexCount / 3U;
    return ArchetypeInstanceMeshRange{
        .firstIndex = firstIndex,
        .indexCount = indexCount,
        .firstVertex = firstVertex,
        .vertexCount = libraryInOut.totalVertexCount - firstVertex,
    };
}

ArchetypeInstanceMeshRange appendGroundVegetationTuftMesh(ArchetypeInstanceMeshLibrary& libraryInOut) {
    // 7 crossed curved tapered 3D blades (35 vertices, 21 triangles) radiating outward from an embedded root clump
    // with per-vertex heightFraction [0..1] for tip wind sway and root-to-tip ambient occlusion darkening.
    constexpr std::uint32_t bladeCount = 7U;
    constexpr float goldenAngleRadians = 2.39996323f;
    constexpr float embeddedRootMeters = -0.06f;

    const std::uint32_t firstVertex = libraryInOut.totalVertexCount;
    const auto firstIndex = static_cast<std::uint32_t>(libraryInOut.triangleIndices.size());

    for (std::uint32_t bladeIndex = 0U; bladeIndex < bladeCount; ++bladeIndex) {
        const float seedHeight = detail::evaluateDeterministicUnitFloat(0x6100U + bladeIndex * 53U);
        const float seedLean = detail::evaluateDeterministicUnitFloat(0x6200U + bladeIndex * 97U);
        const float seedAzimuth = detail::evaluateDeterministicUnitFloat(0x6300U + bladeIndex * 131U);
        const float seedWidth = detail::evaluateDeterministicUnitFloat(0x6400U + bladeIndex * 173U);

        const float azimuthRadians = static_cast<float>(bladeIndex) * goldenAngleRadians + (seedAzimuth - 0.5f) * 0.36f;
        const glm::vec3 outwardRadial{std::cos(azimuthRadians), 0.0f, std::sin(azimuthRadians)};
        const glm::vec3 bladeWidthAxis{-outwardRadial.z, 0.0f, outwardRadial.x};
        const glm::vec3 verticalAxis{0.0f, 1.0f, 0.0f};

        const float rootOffsetRadius =
            0.04f + 0.14f * (static_cast<float>(bladeIndex) / static_cast<float>(bladeCount));
        const float bladeHeight = 0.68f + 0.34f * seedHeight;
        const float bladeHalfWidthBase = 0.062f + 0.026f * seedWidth;
        const float bladeHalfWidthMid = bladeHalfWidthBase * 0.60f;
        const float midOutwardReach = 0.16f + 0.14f * seedLean;
        const float tipOutwardReach = midOutwardReach + 0.24f + 0.18f * seedLean;

        const glm::vec3 rootCenter = outwardRadial * rootOffsetRadius + verticalAxis * embeddedRootMeters;
        const glm::vec3 midCenter =
            outwardRadial * (rootOffsetRadius + midOutwardReach) + verticalAxis * (0.54f * bladeHeight);
        const glm::vec3 tipPosition =
            outwardRadial * (rootOffsetRadius + tipOutwardReach) + verticalAxis * (0.94f * bladeHeight);

        const glm::vec3 baseLeft = rootCenter - bladeWidthAxis * bladeHalfWidthBase;
        const glm::vec3 baseRight = rootCenter + bladeWidthAxis * bladeHalfWidthBase;
        const glm::vec3 midLeft = midCenter - bladeWidthAxis * bladeHalfWidthMid;
        const glm::vec3 midRight = midCenter + bladeWidthAxis * bladeHalfWidthMid;

        // Softly dome-blended curved blade normals with subtle V-crease across width for crisp directional sunlight.
        const glm::vec3 baseFaceNormal = glm::normalize(outwardRadial * 0.48f + verticalAxis * 0.88f);
        const glm::vec3 midFaceNormal = glm::normalize(outwardRadial * 0.36f + verticalAxis * 0.93f);
        const glm::vec3 tipFaceNormal = glm::normalize(outwardRadial * 0.20f + verticalAxis * 0.98f);

        const std::uint32_t baseVertexOffset = libraryInOut.totalVertexCount;
        detail::appendLibraryVertex(libraryInOut, baseLeft, glm::normalize(baseFaceNormal - bladeWidthAxis * 0.24f),
                                    0.0f, 0.38f);
        detail::appendLibraryVertex(libraryInOut, baseRight, glm::normalize(baseFaceNormal + bladeWidthAxis * 0.24f),
                                    0.0f, 0.38f);
        detail::appendLibraryVertex(libraryInOut, midLeft, glm::normalize(midFaceNormal - bladeWidthAxis * 0.20f),
                                    0.48f, 0.78f);
        detail::appendLibraryVertex(libraryInOut, midRight, glm::normalize(midFaceNormal + bladeWidthAxis * 0.20f),
                                    0.48f, 0.78f);
        detail::appendLibraryVertex(libraryInOut, tipPosition, tipFaceNormal, 1.0f, 1.0f);

        const auto indexBaseLeft = static_cast<std::uint16_t>(baseVertexOffset + 0U);
        const auto indexBaseRight = static_cast<std::uint16_t>(baseVertexOffset + 1U);
        const auto indexMidLeft = static_cast<std::uint16_t>(baseVertexOffset + 2U);
        const auto indexMidRight = static_cast<std::uint16_t>(baseVertexOffset + 3U);
        const auto indexTip = static_cast<std::uint16_t>(baseVertexOffset + 4U);

        libraryInOut.triangleIndices.push_back(indexBaseLeft);
        libraryInOut.triangleIndices.push_back(indexBaseRight);
        libraryInOut.triangleIndices.push_back(indexMidRight);
        libraryInOut.triangleIndices.push_back(indexBaseLeft);
        libraryInOut.triangleIndices.push_back(indexMidRight);
        libraryInOut.triangleIndices.push_back(indexMidLeft);
        libraryInOut.triangleIndices.push_back(indexMidLeft);
        libraryInOut.triangleIndices.push_back(indexMidRight);
        libraryInOut.triangleIndices.push_back(indexTip);
    }

    const auto indexCount = static_cast<std::uint32_t>(libraryInOut.triangleIndices.size()) - firstIndex;
    libraryInOut.totalTriangleCount += indexCount / 3U;
    return ArchetypeInstanceMeshRange{
        .firstIndex = firstIndex,
        .indexCount = indexCount,
        .firstVertex = firstVertex,
        .vertexCount = libraryInOut.totalVertexCount - firstVertex,
    };
}

} // namespace

ArchetypeInstanceMeshLibrary buildArchetypeInstanceMeshLibrary() {
    ArchetypeInstanceMeshLibrary library{};
    library.packedVertexWords.reserve(640U);
    library.triangleIndices.reserve(800U);

    // 1U..5U: faceted rock shards/rubble/talus and smooth oblate shoreline/river cobbles; 6U: 7-blade tuft.
    library.categoryRanges[resolveArchetypeInstanceCategoryIndex(archetypeInstanceCategoryChilledCrustBlock)] =
        detail::appendFacetedPolyhedronRockMesh({{1.05f, 0.74f, 0.92f}, -0.18f, 0.22f, 0.18f, 0.04f, 0x51A8C301U},
                                                library);
    library.categoryRanges[resolveArchetypeInstanceCategoryIndex(archetypeInstanceCategoryShorelineClast)] =
        appendRoundedCobbleMesh({{1.00f, 0.60f, 0.86f}, -0.22f, 0.085f, -0.32f, 0x52C4E102U}, library);
    library.categoryRanges[resolveArchetypeInstanceCategoryIndex(archetypeInstanceCategoryCarbonateRubble)] =
        detail::appendFacetedPolyhedronRockMesh({{1.02f, 0.78f, 0.90f}, -0.18f, 0.19f, 0.16f, 0.12f, 0x53B7D903U},
                                                library);
    library.categoryRanges[resolveArchetypeInstanceCategoryIndex(archetypeInstanceCategoryAngularTalusBlock)] =
        detail::appendFacetedPolyhedronRockMesh({{1.00f, 0.88f, 0.88f}, -0.18f, 0.26f, 0.06f, 0.0f, 0x54E9A104U},
                                                library);
    library.categoryRanges[resolveArchetypeInstanceCategoryIndex(archetypeInstanceCategoryRoundedRiverBoulder)] =
        appendRoundedCobbleMesh({{1.00f, 0.62f, 0.85f}, -0.22f, 0.070f, -0.35f, 0x55D1B705U}, library);
    library.categoryRanges[resolveArchetypeInstanceCategoryIndex(archetypeInstanceCategoryGroundVegetationTuft)] =
        appendGroundVegetationTuftMesh(library);
    // Keep the static 16-bit index buffer 4-byte aligned for compute visibility attribute resolution.
    if ((library.triangleIndices.size() & 1U) != 0U) {
        library.triangleIndices.push_back(0U);
    }

    return library;
}

const ArchetypeInstanceMeshLibrary& acquireSharedArchetypeInstanceMeshLibrary() {
    static const ArchetypeInstanceMeshLibrary sharedLibrary = buildArchetypeInstanceMeshLibrary();
    return sharedLibrary;
}

} // namespace derivean::render::archetypeInstances
