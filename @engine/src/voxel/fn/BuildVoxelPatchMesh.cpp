// Cohesive nested planet-to-horizon 3D voxel/cube mesher (Ring 0 at 1/8 m + 1/16 layers through Ring 16 at 262 km horizon, 295 lines).
#include "voxel/fn/BuildVoxelPatchMesh.hpp"

#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::engine::voxel {

namespace {

constexpr std::uint32_t outerRingGridSize = 64U;
constexpr std::int32_t outerRingHalfCells = 32;
constexpr std::int32_t outerRingInnerHoleHalfCells = 16;
constexpr std::uint32_t totalOuterRingCount = 16U;

inline void writeQuadDirect(
    SurfaceVertex*& vertexWriteCursor,
    std::uint32_t*& indexWriteCursor,
    std::uint32_t& baseVertexIndex,
    std::uint32_t& emittedQuadCount,
    const SurfaceVertex& vertex0,
    const SurfaceVertex& vertex1,
    const SurfaceVertex& vertex2,
    const SurfaceVertex& vertex3
) noexcept {
    vertexWriteCursor[0] = vertex0;
    vertexWriteCursor[1] = vertex1;
    vertexWriteCursor[2] = vertex2;
    vertexWriteCursor[3] = vertex3;
    vertexWriteCursor += 4;

    indexWriteCursor[0] = baseVertexIndex + 0U;
    indexWriteCursor[1] = baseVertexIndex + 1U;
    indexWriteCursor[2] = baseVertexIndex + 2U;
    indexWriteCursor[3] = baseVertexIndex + 0U;
    indexWriteCursor[4] = baseVertexIndex + 2U;
    indexWriteCursor[5] = baseVertexIndex + 3U;
    indexWriteCursor += 6;

    baseVertexIndex += 4U;
    emittedQuadCount += 1U;
}

inline float evaluateRingEdgeTaper(double localEastMeters, double localNorthMeters, double halfExtentMeters) noexcept {
    const double radialFraction =
        std::max(std::abs(localEastMeters), std::abs(localNorthMeters)) / halfExtentMeters;
    if (radialFraction <= 0.65) {
        return 1.0f;
    }
    if (radialFraction >= 1.0) {
        return 0.0f;
    }
    const double normalizedTransition = (radialFraction - 0.65) / 0.35;
    const double smoothFactor = normalizedTransition * normalizedTransition * (3.0 - 2.0 * normalizedTransition);
    return static_cast<float>(1.0 - smoothFactor);
}

inline void emitColumnTopAndExposedSides(
    SurfaceVertex*& vertexWriteCursor,
    std::uint32_t*& indexWriteCursor,
    std::uint32_t& baseVertexIndex,
    std::uint32_t& emittedQuadCount,
    float minimumEastMeters,
    float maximumEastMeters,
    float minimumCoordinateZ,
    float maximumCoordinateZ,
    float surfaceHeightMeters,
    float elevationMeters,
    float temperatureKelvin,
    float flowSpeed,
    float eastNeighborTop,
    float westNeighborTop,
    float northNeighborTop,
    float southNeighborTop,
    float edgeSealThreshold
) noexcept {
    const float raisedNeighborCount =
        (eastNeighborTop > surfaceHeightMeters + edgeSealThreshold ? 1.0f : 0.0f) +
        (westNeighborTop > surfaceHeightMeters + edgeSealThreshold ? 1.0f : 0.0f) +
        (northNeighborTop > surfaceHeightMeters + edgeSealThreshold ? 1.0f : 0.0f) +
        (southNeighborTop > surfaceHeightMeters + edgeSealThreshold ? 1.0f : 0.0f);
    const float topAmbientOcclusion = 1.0f - 0.07f * raisedNeighborCount;

    writeQuadDirect(
        vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
        SurfaceVertex{minimumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 0.0f, 1.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, topAmbientOcclusion, 0.0f, 0.0f},
        SurfaceVertex{maximumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 0.0f, 1.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, topAmbientOcclusion, 1.0f, 0.0f},
        SurfaceVertex{maximumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 0.0f, 1.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, topAmbientOcclusion, 1.0f, 1.0f},
        SurfaceVertex{minimumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 0.0f, 1.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, topAmbientOcclusion, 0.0f, 1.0f}
    );

    if (surfaceHeightMeters > eastNeighborTop + 1.0e-4f) {
        writeQuadDirect(
            vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
            SurfaceVertex{maximumEastMeters, eastNeighborTop, maximumCoordinateZ, 1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.80f, 0.0f, 0.0f},
            SurfaceVertex{maximumEastMeters, eastNeighborTop, minimumCoordinateZ, 1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.80f, 1.0f, 0.0f},
            SurfaceVertex{maximumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.94f, 1.0f, 1.0f},
            SurfaceVertex{maximumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.94f, 0.0f, 1.0f}
        );
    }
    if (surfaceHeightMeters > westNeighborTop + 1.0e-4f) {
        writeQuadDirect(
            vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
            SurfaceVertex{minimumEastMeters, westNeighborTop, minimumCoordinateZ, -1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.78f, 0.0f, 0.0f},
            SurfaceVertex{minimumEastMeters, westNeighborTop, maximumCoordinateZ, -1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.78f, 1.0f, 0.0f},
            SurfaceVertex{minimumEastMeters, surfaceHeightMeters, maximumCoordinateZ, -1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.92f, 1.0f, 1.0f},
            SurfaceVertex{minimumEastMeters, surfaceHeightMeters, minimumCoordinateZ, -1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.92f, 0.0f, 1.0f}
        );
    }
    if (surfaceHeightMeters > northNeighborTop + 1.0e-4f) {
        writeQuadDirect(
            vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
            SurfaceVertex{maximumEastMeters, northNeighborTop, minimumCoordinateZ, 0.0f, 0.0f, -1.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.79f, 0.0f, 0.0f},
            SurfaceVertex{minimumEastMeters, northNeighborTop, minimumCoordinateZ, 0.0f, 0.0f, -1.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.79f, 1.0f, 0.0f},
            SurfaceVertex{minimumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 0.0f, 0.0f, -1.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.93f, 1.0f, 1.0f},
            SurfaceVertex{maximumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 0.0f, 0.0f, -1.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.93f, 0.0f, 1.0f}
        );
    }
    if (surfaceHeightMeters > southNeighborTop + 1.0e-4f) {
        writeQuadDirect(
            vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
            SurfaceVertex{minimumEastMeters, southNeighborTop, maximumCoordinateZ, 0.0f, 0.0f, 1.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.81f, 0.0f, 0.0f},
            SurfaceVertex{maximumEastMeters, southNeighborTop, maximumCoordinateZ, 0.0f, 0.0f, 1.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.81f, 1.0f, 0.0f},
            SurfaceVertex{maximumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 0.0f, 0.0f, 1.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.95f, 1.0f, 1.0f},
            SurfaceVertex{minimumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 0.0f, 0.0f, 1.0f, temperatureKelvin, elevationMeters, flowSpeed, 0.95f, 0.0f, 1.0f}
        );
    }
}

} // namespace

void buildPlanetSurfaceRingsMesh(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    LocalVoxelPatch& localVoxelPatch,
    const SurfaceAnchor& surfaceAnchor,
    SurfaceMeshData& meshOut
) {
    const std::uint32_t widthEast = localVoxelPatch.columnCountEast;
    const std::uint32_t widthNorth = localVoxelPatch.columnCountNorth;
    const std::size_t fineColumnCount = static_cast<std::size_t>(widthEast) * widthNorth;

    // Reference planetary sample and local tangent gradients at SurfaceAnchor (for fast near-field rings).
    const simulation::planet::PlanetContinuousSample anchorSample =
        simulation::planet::samplePlanetContinuousAtDirection(
            planetGrid, planetConfiguration, planetState, surfaceAnchor.anchorDirection
        );
    constexpr double gradientProbeMeters = 2000.0;
    const simulation::planet::PlanetContinuousSample eastProbeSample =
        simulation::planet::samplePlanetContinuousAtDirection(
            planetGrid,
            planetConfiguration,
            planetState,
            convertLocalOffsetToPlanetDirection(surfaceAnchor, gradientProbeMeters, 0.0)
        );
    const simulation::planet::PlanetContinuousSample northProbeSample =
        simulation::planet::samplePlanetContinuousAtDirection(
            planetGrid,
            planetConfiguration,
            planetState,
            convertLocalOffsetToPlanetDirection(surfaceAnchor, 0.0, gradientProbeMeters)
        );

    const double anchorElevationMeters = anchorSample.surfaceElevationOffsetMeters;
    const double elevationGradientEast =
        (eastProbeSample.surfaceElevationOffsetMeters - anchorElevationMeters) / gradientProbeMeters;
    const double elevationGradientNorth =
        (northProbeSample.surfaceElevationOffsetMeters - anchorElevationMeters) / gradientProbeMeters;
    const double temperatureGradientEast =
        (eastProbeSample.temperatureKelvin - anchorSample.temperatureKelvin) / gradientProbeMeters;
    const double temperatureGradientNorth =
        (northProbeSample.temperatureKelvin - anchorSample.temperatureKelvin) / gradientProbeMeters;

    const double halfWidthEast = 0.5 * static_cast<double>(widthEast) * localVoxelPatch.columnSpacingMeters;
    const double halfWidthNorth = 0.5 * static_cast<double>(widthNorth) * localVoxelPatch.columnSpacingMeters;
    const double inverseDoubleRadius = 1.0 / (2.0 * surfaceAnchor.planetRadiusMeters);
    const double inverseSixteenthStep = 1.0 / surfaceLayerStepMeters;

    float* fineTopHeights = localVoxelPatch.scratchMeshedTopHeightMeters.data();
    float* fineFlowSpeeds = localVoxelPatch.scratchMeshedFlowSpeed.data();

    // Precompute Ring 0 quantized 1/8 m + 1/16 vertical surface heights smoothly blended into planetary datum.
    for (std::uint32_t northIndex = 0; northIndex < widthNorth; ++northIndex) {
        const double centerNorth = (static_cast<double>(northIndex) + 0.5) * localVoxelPatch.columnSpacingMeters - halfWidthNorth;
        const double northSquared = centerNorth * centerNorth;
        const std::size_t rowOffset = static_cast<std::size_t>(northIndex) * widthEast;

        for (std::uint32_t eastIndex = 0; eastIndex < widthEast; ++eastIndex) {
            const std::size_t columnIndex = rowOffset + eastIndex;
            const double centerEast = (static_cast<double>(eastIndex) + 0.5) * localVoxelPatch.columnSpacingMeters - halfWidthEast;
            const double taperWeight = evaluateRingEdgeTaper(centerEast, centerNorth, halfWidthEast);

            const double planetaryRelativeHeight =
                centerEast * elevationGradientEast + centerNorth * elevationGradientNorth;
            const double localWaveHeight =
                (localVoxelPatch.magmaDepthMeters[columnIndex] - localVoxelPatch.referenceLocalDepthMeters) * taperWeight;
            const double quantizedHeight =
                std::floor((planetaryRelativeHeight + localWaveHeight) * inverseSixteenthStep) * surfaceLayerStepMeters;
            const double curvatureDrop = (centerEast * centerEast + northSquared) * inverseDoubleRadius;
            fineTopHeights[columnIndex] = static_cast<float>(quantizedHeight - curvatureDrop);

            const double inverseDepth = 1.0 / localVoxelPatch.magmaDepthMeters[columnIndex];
            const double velocityEast = localVoxelPatch.momentumEastMetersSquaredPerSecond[columnIndex] * inverseDepth;
            const double velocityNorth = localVoxelPatch.momentumNorthMetersSquaredPerSecond[columnIndex] * inverseDepth;
            const double localSpeed = std::sqrt(velocityEast * velocityEast + velocityNorth * velocityNorth);
            fineFlowSpeeds[columnIndex] = static_cast<float>(
                localSpeed * taperWeight + anchorSample.flowSpeedMetersPerSecond * (1.0 - taperWeight)
            );
        }
    }

    // Grow persistent vertex/index backing buffers only once; never shrink or zero-fill per frame.
    const std::size_t maximumQuads = fineColumnCount * 5U + static_cast<std::size_t>(totalOuterRingCount) * 3072U * 5U;
    if (meshOut.vertices.size() < maximumQuads * 4U) {
        meshOut.vertices.resize(maximumQuads * 4U);
        meshOut.indices.resize(maximumQuads * 6U);
    }

    SurfaceVertex* vertexWriteCursor = meshOut.vertices.data();
    std::uint32_t* indexWriteCursor = meshOut.indices.data();
    std::uint32_t baseVertexIndex = 0U;
    std::uint32_t emittedQuadCount = 0U;

    const float fineStep = static_cast<float>(localVoxelPatch.columnSpacingMeters);

    // Emit Ring 0 (0.125 m voxels + 1/16 vertical surface layers right around the player).
    for (std::uint32_t northIndex = 0; northIndex < widthNorth; ++northIndex) {
        const float minimumNorthMeters = static_cast<float>(northIndex) * fineStep - static_cast<float>(halfWidthNorth);
        const float maximumNorthMeters = minimumNorthMeters + fineStep;
        const float minimumCoordinateZ = -maximumNorthMeters;
        const float maximumCoordinateZ = -minimumNorthMeters;
        const double centerNorth = minimumNorthMeters + 0.5 * fineStep;
        const std::size_t rowOffset = static_cast<std::size_t>(northIndex) * widthEast;

        for (std::uint32_t eastIndex = 0; eastIndex < widthEast; ++eastIndex) {
            const float minimumEastMeters = static_cast<float>(eastIndex) * fineStep - static_cast<float>(halfWidthEast);
            const float maximumEastMeters = minimumEastMeters + fineStep;
            const double centerEast = minimumEastMeters + 0.5 * fineStep;
            const std::size_t columnIndex = rowOffset + eastIndex;

            const float surfaceHeightMeters = fineTopHeights[columnIndex];
            const float taperWeight = evaluateRingEdgeTaper(centerEast, centerNorth, halfWidthEast);
            const float planetaryTemperatureKelvin = static_cast<float>(
                anchorSample.temperatureKelvin + centerEast * temperatureGradientEast + centerNorth * temperatureGradientNorth
            );
            const float temperatureKelvin =
                static_cast<float>(localVoxelPatch.temperatureKelvin[columnIndex]) * taperWeight +
                planetaryTemperatureKelvin * (1.0f - taperWeight);
            const float flowSpeed = fineFlowSpeeds[columnIndex];

            const float perimeterSealHeightMeters = surfaceHeightMeters - 0.25f;
            const float eastNeighborTop = (eastIndex + 1U < widthEast) ? fineTopHeights[columnIndex + 1U] : perimeterSealHeightMeters;
            const float westNeighborTop = (eastIndex > 0U) ? fineTopHeights[columnIndex - 1U] : perimeterSealHeightMeters;
            const float northNeighborTop = (northIndex + 1U < widthNorth) ? fineTopHeights[columnIndex + widthEast] : perimeterSealHeightMeters;
            const float southNeighborTop = (northIndex > 0U) ? fineTopHeights[columnIndex - widthEast] : perimeterSealHeightMeters;

            emitColumnTopAndExposedSides(
                vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
                minimumEastMeters, maximumEastMeters, minimumCoordinateZ, maximumCoordinateZ, surfaceHeightMeters,
                static_cast<float>(anchorElevationMeters) + surfaceHeightMeters,
                temperatureKelvin, flowSpeed,
                eastNeighborTop, westNeighborTop, northNeighborTop, southNeighborTop,
                0.001f
            );
        }
    }

    // Emit Rings 1..16 (0.25 m up to 8,192 m cubes reaching 262 km curved planetary horizon).
    std::array<float, outerRingGridSize * outerRingGridSize> ringTopHeights{};
    std::array<float, outerRingGridSize * outerRingGridSize> ringElevations{};
    std::array<float, outerRingGridSize * outerRingGridSize> ringTemperatures{};
    std::array<float, outerRingGridSize * outerRingGridSize> ringFlowSpeeds{};

    const double inverseTwelveRadiusSquared = 1.0 / (12.0 * surfaceAnchor.planetRadiusMeters * surfaceAnchor.planetRadiusMeters);
    std::uint32_t coherentTriangleHint = 0U;

    for (std::uint32_t ringLevel = 1U; ringLevel <= totalOuterRingCount; ++ringLevel) {
        const double ringStepMeters = voxelSizeMeters * static_cast<double>(1U << ringLevel);
        const float ringStepFloat = static_cast<float>(ringStepMeters);
        const bool useExactSphericalSample = (ringLevel >= 10U);
        const double verticalQuantizationStep = std::clamp(ringStepMeters * 0.125, surfaceLayerStepMeters, 1.0);
        const double inverseVerticalQuantization = 1.0 / verticalQuantizationStep;

        for (std::int32_t northCell = -outerRingHalfCells; northCell < outerRingHalfCells; ++northCell) {
            const std::uint32_t rowIndex = static_cast<std::uint32_t>(northCell + outerRingHalfCells);
            const double centerNorth = (static_cast<double>(northCell) + 0.5) * ringStepMeters;
            const double northSquared = centerNorth * centerNorth;
            const std::size_t rowOffset = static_cast<std::size_t>(rowIndex) * outerRingGridSize;

            for (std::int32_t eastCell = -outerRingHalfCells; eastCell < outerRingHalfCells; ++eastCell) {
                if (eastCell >= -outerRingInnerHoleHalfCells && eastCell < outerRingInnerHoleHalfCells &&
                    northCell >= -outerRingInnerHoleHalfCells && northCell < outerRingInnerHoleHalfCells) {
                    continue;
                }
                const std::uint32_t columnIndexInRing = static_cast<std::uint32_t>(eastCell + outerRingHalfCells);
                const std::size_t flatIndex = rowOffset + columnIndexInRing;
                const double centerEast = (static_cast<double>(eastCell) + 0.5) * ringStepMeters;

                double relativeElevation = 0.0;
                double absoluteElevation = anchorElevationMeters;
                double temperatureKelvin = anchorSample.temperatureKelvin;
                double flowSpeed = anchorSample.flowSpeedMetersPerSecond;

                if (useExactSphericalSample) {
                    const simulation::math::Vector3Double planetDirection =
                        convertLocalOffsetToPlanetDirection(surfaceAnchor, centerEast, centerNorth);
                    const simulation::planet::PlanetContinuousSample planetSample =
                        simulation::planet::samplePlanetContinuousWithHint(
                            planetGrid, planetConfiguration, planetState, planetDirection, coherentTriangleHint
                        );
                    absoluteElevation = planetSample.surfaceElevationOffsetMeters;
                    relativeElevation = absoluteElevation - anchorElevationMeters;
                    temperatureKelvin = planetSample.temperatureKelvin;
                    flowSpeed = planetSample.flowSpeedMetersPerSecond;
                } else {
                    relativeElevation = centerEast * elevationGradientEast + centerNorth * elevationGradientNorth;
                    absoluteElevation = anchorElevationMeters + relativeElevation;
                    temperatureKelvin =
                        anchorSample.temperatureKelvin + centerEast * temperatureGradientEast + centerNorth * temperatureGradientNorth;
                }

                const double quantizedRelativeElevation =
                    std::floor(relativeElevation * inverseVerticalQuantization) * verticalQuantizationStep;
                // Fourth-order spherical curvature drop R*(1 - cos(d/R)) accurate to 0.1 mm at 262 km with zero trig calls.
                const double distanceSquared = centerEast * centerEast + northSquared;
                const double curvatureDrop =
                    (distanceSquared * inverseDoubleRadius) * (1.0 - distanceSquared * inverseTwelveRadiusSquared);

                ringTopHeights[flatIndex] = static_cast<float>(quantizedRelativeElevation - curvatureDrop);
                ringElevations[flatIndex] = static_cast<float>(absoluteElevation);
                ringTemperatures[flatIndex] = static_cast<float>(temperatureKelvin);
                ringFlowSpeeds[flatIndex] = static_cast<float>(flowSpeed);
            }
        }

        const float ringSealDropMeters = std::max(ringStepFloat * 0.25f, 0.5f);

        for (std::int32_t northCell = -outerRingHalfCells; northCell < outerRingHalfCells; ++northCell) {
            const std::uint32_t rowIndex = static_cast<std::uint32_t>(northCell + outerRingHalfCells);
            const float minimumNorthMeters = static_cast<float>(northCell) * ringStepFloat;
            const float maximumNorthMeters = minimumNorthMeters + ringStepFloat;
            const float minimumCoordinateZ = -maximumNorthMeters;
            const float maximumCoordinateZ = -minimumNorthMeters;
            const std::size_t rowOffset = static_cast<std::size_t>(rowIndex) * outerRingGridSize;

            for (std::int32_t eastCell = -outerRingHalfCells; eastCell < outerRingHalfCells; ++eastCell) {
                if (eastCell >= -outerRingInnerHoleHalfCells && eastCell < outerRingInnerHoleHalfCells &&
                    northCell >= -outerRingInnerHoleHalfCells && northCell < outerRingInnerHoleHalfCells) {
                    continue;
                }
                const std::uint32_t columnIndexInRing = static_cast<std::uint32_t>(eastCell + outerRingHalfCells);
                const std::size_t flatIndex = rowOffset + columnIndexInRing;
                const float minimumEastMeters = static_cast<float>(eastCell) * ringStepFloat;
                const float maximumEastMeters = minimumEastMeters + ringStepFloat;
                const float surfaceHeightMeters = ringTopHeights[flatIndex];

                auto sampleRingNeighbor = [&](std::int32_t targetEast, std::int32_t targetNorth) noexcept -> float {
                    if (targetEast < -outerRingHalfCells || targetEast >= outerRingHalfCells ||
                        targetNorth < -outerRingHalfCells || targetNorth >= outerRingHalfCells) {
                        return surfaceHeightMeters - ringSealDropMeters;
                    }
                    if (targetEast >= -outerRingInnerHoleHalfCells && targetEast < outerRingInnerHoleHalfCells &&
                        targetNorth >= -outerRingInnerHoleHalfCells && targetNorth < outerRingInnerHoleHalfCells) {
                        return surfaceHeightMeters - ringSealDropMeters;
                    }
                    const std::size_t neighborIndex =
                        static_cast<std::size_t>(targetNorth + outerRingHalfCells) * outerRingGridSize +
                        static_cast<std::size_t>(targetEast + outerRingHalfCells);
                    return ringTopHeights[neighborIndex];
                };

                emitColumnTopAndExposedSides(
                    vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
                    minimumEastMeters, maximumEastMeters, minimumCoordinateZ, maximumCoordinateZ, surfaceHeightMeters,
                    ringElevations[flatIndex],
                    ringTemperatures[flatIndex],
                    ringFlowSpeeds[flatIndex],
                    sampleRingNeighbor(eastCell + 1, northCell),
                    sampleRingNeighbor(eastCell - 1, northCell),
                    sampleRingNeighbor(eastCell, northCell + 1),
                    sampleRingNeighbor(eastCell, northCell - 1),
                    0.02f
                );
            }
        }
    }

    meshOut.activeVertexCount = static_cast<std::uint32_t>(vertexWriteCursor - meshOut.vertices.data());
    meshOut.activeIndexCount = static_cast<std::uint32_t>(indexWriteCursor - meshOut.indices.data());
    meshOut.emittedQuadCount = emittedQuadCount;
}

} // namespace derivean::engine::voxel
