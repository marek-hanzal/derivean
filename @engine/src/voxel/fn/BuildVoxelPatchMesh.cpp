// Cohesive lock-free parallel planet-to-horizon 3D voxel/cube mesher driven by the 12-ring finite-volume
// fluid cascade (0.125 m + 1/16 layers out to 16.4 km live swells + 262 km horizon, 310 lines).
#include "voxel/fn/BuildVoxelPatchMesh.hpp"

#include "fluid/fn/NestedFluidCascadeSolver.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/constant/VoxelConstants.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>

namespace derivean::engine::voxel {

namespace {

constexpr std::uint32_t outerRingGridSize = 64U;
constexpr std::int32_t outerRingHalfCells = 32;
constexpr std::int32_t outerRingInnerHoleHalfCells = 16;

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
    const float topAmbientOcclusion = 1.0f - 0.075f * raisedNeighborCount;

    writeQuadDirect(
        vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
        SurfaceVertex{minimumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 0.0f, 1.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, topAmbientOcclusion, 0.0f, 0.0f},
        SurfaceVertex{maximumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 0.0f, 1.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, topAmbientOcclusion, 1.0f, 0.0f},
        SurfaceVertex{maximumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 0.0f, 1.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, topAmbientOcclusion, 1.0f, 1.0f},
        SurfaceVertex{minimumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 0.0f, 1.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, topAmbientOcclusion, 0.0f, 1.0f}
    );

    if (surfaceHeightMeters > eastNeighborTop + 1.0e-4f) {
        writeQuadDirect(
            vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
            SurfaceVertex{maximumEastMeters, eastNeighborTop, maximumCoordinateZ, 1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, 0.78f, 0.0f, 0.0f},
            SurfaceVertex{maximumEastMeters, eastNeighborTop, minimumCoordinateZ, 1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, 0.78f, 1.0f, 0.0f},
            SurfaceVertex{maximumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, 0.94f, 1.0f, 1.0f},
            SurfaceVertex{maximumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, 0.94f, 0.0f, 1.0f}
        );
    }
    if (surfaceHeightMeters > westNeighborTop + 1.0e-4f) {
        writeQuadDirect(
            vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
            SurfaceVertex{minimumEastMeters, westNeighborTop, minimumCoordinateZ, -1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, 0.76f, 0.0f, 0.0f},
            SurfaceVertex{minimumEastMeters, westNeighborTop, maximumCoordinateZ, -1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, 0.76f, 1.0f, 0.0f},
            SurfaceVertex{minimumEastMeters, surfaceHeightMeters, maximumCoordinateZ, -1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, 0.92f, 1.0f, 1.0f},
            SurfaceVertex{minimumEastMeters, surfaceHeightMeters, minimumCoordinateZ, -1.0f, 0.0f, 0.0f, temperatureKelvin, elevationMeters, 0.0f, 0.92f, 0.0f, 1.0f}
        );
    }
    if (surfaceHeightMeters > northNeighborTop + 1.0e-4f) {
        writeQuadDirect(
            vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
            SurfaceVertex{maximumEastMeters, northNeighborTop, minimumCoordinateZ, 0.0f, 0.0f, -1.0f, temperatureKelvin, elevationMeters, 0.0f, 0.77f, 0.0f, 0.0f},
            SurfaceVertex{minimumEastMeters, northNeighborTop, minimumCoordinateZ, 0.0f, 0.0f, -1.0f, temperatureKelvin, elevationMeters, 0.0f, 0.77f, 1.0f, 0.0f},
            SurfaceVertex{minimumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 0.0f, 0.0f, -1.0f, temperatureKelvin, elevationMeters, 0.0f, 0.93f, 1.0f, 1.0f},
            SurfaceVertex{maximumEastMeters, surfaceHeightMeters, minimumCoordinateZ, 0.0f, 0.0f, -1.0f, temperatureKelvin, elevationMeters, 0.0f, 0.93f, 0.0f, 1.0f}
        );
    }
    if (surfaceHeightMeters > southNeighborTop + 1.0e-4f) {
        writeQuadDirect(
            vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
            SurfaceVertex{minimumEastMeters, southNeighborTop, maximumCoordinateZ, 0.0f, 0.0f, 1.0f, temperatureKelvin, elevationMeters, 0.0f, 0.79f, 0.0f, 0.0f},
            SurfaceVertex{maximumEastMeters, southNeighborTop, maximumCoordinateZ, 0.0f, 0.0f, 1.0f, temperatureKelvin, elevationMeters, 0.0f, 0.79f, 1.0f, 0.0f},
            SurfaceVertex{maximumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 0.0f, 0.0f, 1.0f, temperatureKelvin, elevationMeters, 0.0f, 0.95f, 1.0f, 1.0f},
            SurfaceVertex{minimumEastMeters, surfaceHeightMeters, maximumCoordinateZ, 0.0f, 0.0f, 1.0f, temperatureKelvin, elevationMeters, 0.0f, 0.95f, 0.0f, 1.0f}
        );
    }
}

} // namespace

void buildPlanetSurfaceRingsMesh(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    fluid::NestedFluidCascade& fluidCascade,
    const SurfaceAnchor& surfaceAnchor,
    fluid::FluidWorkerPool& workerPool,
    SurfaceMeshData& meshOut
) {
    constexpr std::uint32_t totalRings = fluid::NestedFluidCascade::totalRenderedRingCount;
    constexpr std::uint32_t widthEast = fluid::NestedFluidCascade::ringColumnCount;
    constexpr std::uint32_t widthNorth = fluid::NestedFluidCascade::ringColumnCount;
    constexpr std::size_t fineColumnCount = static_cast<std::size_t>(widthEast) * widthNorth;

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

    const double inverseDoubleRadius = 1.0 / (2.0 * surfaceAnchor.planetRadiusMeters);
    const double inverseTwelveRadiusSquared =
        1.0 / (12.0 * surfaceAnchor.planetRadiusMeters * surfaceAnchor.planetRadiusMeters);
    const double inverseSixteenthStep = 1.0 / surfaceLayerStepMeters;

    if (fluidCascade.scratchPerRingMeshes.size() < totalRings) {
        fluidCascade.scratchPerRingMeshes.resize(totalRings);
    }

    // Build all 17 concentric surface rings in parallel across CPU worker threads.
    workerPool.executeParallelFor(totalRings, [&](std::uint32_t ringLevel) {
        SurfaceMeshData& ringMesh = fluidCascade.scratchPerRingMeshes[ringLevel];

        if (ringLevel == 0U) {
            constexpr std::size_t maximumRing0Quads = fineColumnCount * 5U;
            if (ringMesh.vertices.size() < maximumRing0Quads * 4U) {
                ringMesh.vertices.resize(maximumRing0Quads * 4U);
                ringMesh.indices.resize(maximumRing0Quads * 6U);
            }

            const double halfWidthEast = 0.5 * static_cast<double>(widthEast) * voxelSizeMeters;
            const double halfWidthNorth = 0.5 * static_cast<double>(widthNorth) * voxelSizeMeters;
            float* fineTopHeights = fluidCascade.scratchFineTopHeightMeters.data();
            float* fineTemperatures = fluidCascade.scratchFineTemperatureKelvin.data();

            for (std::uint32_t northIndex = 0; northIndex < widthNorth; ++northIndex) {
                const double centerNorth = (static_cast<double>(northIndex) + 0.5) * voxelSizeMeters - halfWidthNorth;
                const double northSquared = centerNorth * centerNorth;
                const std::size_t rowOffset = static_cast<std::size_t>(northIndex) * widthEast;

                for (std::uint32_t eastIndex = 0; eastIndex < widthEast; ++eastIndex) {
                    const std::size_t columnIndex = rowOffset + eastIndex;
                    const double centerEast = (static_cast<double>(eastIndex) + 0.5) * voxelSizeMeters - halfWidthEast;

                    double waveHeightOffset = 0.0;
                    double temperatureOffset = 0.0;
                    fluid::evaluateCascadeHeightAndTemperatureAtLocalMeters(
                        fluidCascade, centerEast, centerNorth, 0U, waveHeightOffset, temperatureOffset
                    );

                    const double totalRelativeHeight =
                        centerEast * elevationGradientEast + centerNorth * elevationGradientNorth + waveHeightOffset;
                    const std::int64_t totalSixteenths =
                        static_cast<std::int64_t>(std::floor(totalRelativeHeight * inverseSixteenthStep));
                    fluidCascade.fineIntegerVoxelTopIndex[columnIndex] = static_cast<std::int32_t>(totalSixteenths >> 4);
                    fluidCascade.fineSurfaceLayerSixteenths[columnIndex] = static_cast<std::uint8_t>(totalSixteenths & 15);

                    const double quantizedHeight = static_cast<double>(totalSixteenths) * surfaceLayerStepMeters;
                    const double curvatureDrop = (centerEast * centerEast + northSquared) * inverseDoubleRadius;
                    fineTopHeights[columnIndex] = static_cast<float>(quantizedHeight - curvatureDrop);
                    fineTemperatures[columnIndex] = static_cast<float>(std::clamp(
                        anchorSample.temperatureKelvin + centerEast * temperatureGradientEast + centerNorth * temperatureGradientNorth + temperatureOffset,
                        1650.0,
                        2750.0
                    ));
                }
            }

            SurfaceVertex* vertexWriteCursor = ringMesh.vertices.data();
            std::uint32_t* indexWriteCursor = ringMesh.indices.data();
            std::uint32_t baseVertexIndex = 0U;
            std::uint32_t emittedQuadCount = 0U;
            const float fineStep = static_cast<float>(voxelSizeMeters);

            for (std::uint32_t northIndex = 0; northIndex < widthNorth; ++northIndex) {
                const float minimumNorthMeters = static_cast<float>(northIndex) * fineStep - static_cast<float>(halfWidthNorth);
                const float maximumNorthMeters = minimumNorthMeters + fineStep;
                const float minimumCoordinateZ = -maximumNorthMeters;
                const float maximumCoordinateZ = -minimumNorthMeters;
                const std::size_t rowOffset = static_cast<std::size_t>(northIndex) * widthEast;

                for (std::uint32_t eastIndex = 0; eastIndex < widthEast; ++eastIndex) {
                    const float minimumEastMeters = static_cast<float>(eastIndex) * fineStep - static_cast<float>(halfWidthEast);
                    const float maximumEastMeters = minimumEastMeters + fineStep;
                    const std::size_t columnIndex = rowOffset + eastIndex;
                    const float surfaceHeightMeters = fineTopHeights[columnIndex];
                    const float perimeterSealHeightMeters = surfaceHeightMeters - 0.35f;

                    emitColumnTopAndExposedSides(
                        vertexWriteCursor, indexWriteCursor, baseVertexIndex, emittedQuadCount,
                        minimumEastMeters, maximumEastMeters, minimumCoordinateZ, maximumCoordinateZ, surfaceHeightMeters,
                        static_cast<float>(anchorElevationMeters) + surfaceHeightMeters,
                        fineTemperatures[columnIndex],
                        (eastIndex + 1U < widthEast) ? fineTopHeights[columnIndex + 1U] : perimeterSealHeightMeters,
                        (eastIndex > 0U) ? fineTopHeights[columnIndex - 1U] : perimeterSealHeightMeters,
                        (northIndex + 1U < widthNorth) ? fineTopHeights[columnIndex + widthEast] : perimeterSealHeightMeters,
                        (northIndex > 0U) ? fineTopHeights[columnIndex - widthEast] : perimeterSealHeightMeters,
                        0.001f
                    );
                }
            }

            ringMesh.activeVertexCount = static_cast<std::uint32_t>(vertexWriteCursor - ringMesh.vertices.data());
            ringMesh.activeIndexCount = static_cast<std::uint32_t>(indexWriteCursor - ringMesh.indices.data());
            ringMesh.emittedQuadCount = emittedQuadCount;
            return;
        }

        // Rings 1..16 (3,072 outer columns per ring).
        constexpr std::size_t maximumOuterRingQuads = 3072U * 5U;
        if (ringMesh.vertices.size() < maximumOuterRingQuads * 4U) {
            ringMesh.vertices.resize(maximumOuterRingQuads * 4U);
            ringMesh.indices.resize(maximumOuterRingQuads * 6U);
        }

        std::array<float, outerRingGridSize * outerRingGridSize> ringTopHeights{};
        std::array<float, outerRingGridSize * outerRingGridSize> ringElevations{};
        std::array<float, outerRingGridSize * outerRingGridSize> ringTemperatures{};
        std::uint32_t coherentTriangleHint = 0U;

        const double ringStepMeters = voxelSizeMeters * static_cast<double>(1U << ringLevel);
        const float ringStepFloat = static_cast<float>(ringStepMeters);
        const bool useExactSphericalSample = (ringLevel >= 10U);
        const bool hasLiveFluidWaves = (ringLevel < fluid::NestedFluidCascade::activeFluidRingCount);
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
                } else {
                    relativeElevation = centerEast * elevationGradientEast + centerNorth * elevationGradientNorth;
                    absoluteElevation = anchorElevationMeters + relativeElevation;
                    temperatureKelvin =
                        anchorSample.temperatureKelvin + centerEast * temperatureGradientEast + centerNorth * temperatureGradientNorth;
                }

                if (hasLiveFluidWaves) {
                    double waveHeightOffset = 0.0;
                    double temperatureOffset = 0.0;
                    fluid::evaluateCascadeHeightAndTemperatureAtLocalMeters(
                        fluidCascade, centerEast, centerNorth, ringLevel, waveHeightOffset, temperatureOffset
                    );
                    relativeElevation += waveHeightOffset;
                    absoluteElevation += waveHeightOffset;
                    temperatureKelvin = std::clamp(temperatureKelvin + temperatureOffset, 1650.0, 2750.0);
                }

                const double quantizedRelativeElevation =
                    std::floor(relativeElevation * inverseVerticalQuantization) * verticalQuantizationStep;
                const double distanceSquared = centerEast * centerEast + northSquared;
                const double curvatureDrop =
                    (distanceSquared * inverseDoubleRadius) * (1.0 - distanceSquared * inverseTwelveRadiusSquared);

                ringTopHeights[flatIndex] = static_cast<float>(quantizedRelativeElevation - curvatureDrop);
                ringElevations[flatIndex] = static_cast<float>(absoluteElevation);
                ringTemperatures[flatIndex] = static_cast<float>(temperatureKelvin);
            }
        }

        SurfaceVertex* vertexWriteCursor = ringMesh.vertices.data();
        std::uint32_t* indexWriteCursor = ringMesh.indices.data();
        std::uint32_t baseVertexIndex = 0U;
        std::uint32_t emittedQuadCount = 0U;
        const float ringSealDropMeters = std::max(ringStepFloat * 0.35f, 0.75f);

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
                    sampleRingNeighbor(eastCell + 1, northCell),
                    sampleRingNeighbor(eastCell - 1, northCell),
                    sampleRingNeighbor(eastCell, northCell + 1),
                    sampleRingNeighbor(eastCell, northCell - 1),
                    0.02f
                );
            }
        }

        ringMesh.activeVertexCount = static_cast<std::uint32_t>(vertexWriteCursor - ringMesh.vertices.data());
        ringMesh.activeIndexCount = static_cast<std::uint32_t>(indexWriteCursor - ringMesh.indices.data());
        ringMesh.emittedQuadCount = emittedQuadCount;
    });

    // Compute prefix sums across the 17 ring slices and compact into meshOut in parallel.
    std::array<std::uint32_t, totalRings> vertexOffsets{};
    std::array<std::uint32_t, totalRings> indexOffsets{};
    std::uint32_t totalVertices = 0U;
    std::uint32_t totalIndices = 0U;
    std::uint32_t totalQuads = 0U;

    for (std::uint32_t ringLevel = 0U; ringLevel < totalRings; ++ringLevel) {
        vertexOffsets[ringLevel] = totalVertices;
        indexOffsets[ringLevel] = totalIndices;
        totalVertices += fluidCascade.scratchPerRingMeshes[ringLevel].activeVertexCount;
        totalIndices += fluidCascade.scratchPerRingMeshes[ringLevel].activeIndexCount;
        totalQuads += fluidCascade.scratchPerRingMeshes[ringLevel].emittedQuadCount;
    }

    if (meshOut.vertices.size() < totalVertices) {
        meshOut.vertices.resize(totalVertices);
    }
    if (meshOut.indices.size() < totalIndices) {
        meshOut.indices.resize(totalIndices);
    }

    workerPool.executeParallelFor(totalRings, [&](std::uint32_t ringLevel) {
        const SurfaceMeshData& sourceRing = fluidCascade.scratchPerRingMeshes[ringLevel];
        const std::uint32_t vertexBase = vertexOffsets[ringLevel];
        const std::uint32_t indexBase = indexOffsets[ringLevel];
        if (sourceRing.activeVertexCount > 0U) {
            std::memcpy(
                meshOut.vertices.data() + vertexBase,
                sourceRing.vertices.data(),
                static_cast<std::size_t>(sourceRing.activeVertexCount) * sizeof(SurfaceVertex)
            );
        }
        std::uint32_t* destinationIndices = meshOut.indices.data() + indexBase;
        const std::uint32_t* sourceIndices = sourceRing.indices.data();
        for (std::uint32_t indexSlot = 0U; indexSlot < sourceRing.activeIndexCount; ++indexSlot) {
            destinationIndices[indexSlot] = sourceIndices[indexSlot] + vertexBase;
        }
    });

    meshOut.activeVertexCount = totalVertices;
    meshOut.activeIndexCount = totalIndices;
    meshOut.emittedQuadCount = totalQuads;
}

} // namespace derivean::engine::voxel
