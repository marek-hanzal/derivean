#pragma once

#include "OffscreenGpuReadbackTarget.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet/service/PlanetControl.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <glm/geometric.hpp>
#include <thread>
#include <vector>

namespace derivean::application::test {

struct VolumetricAuditSite {
    const char* identifier = "";
    glm::dvec3 directionUnit{0.0, 1.0, 0.0};
    double yawRadians = 0.0, altitudeMeters = 2.0, pitchRadians = -0.20, score = -1.0e9;
    bool found = false;
};

struct VolumetricFrameMetrics {
    double medianMilliseconds = 0.0, framesPerSecond = 0.0;
    std::size_t visibleBricks = 0U, residentGpuBricks = 0U, uploadedTriangles = 0U, coveredStaticChunks = 0U;
    std::uint32_t remainingHeightfieldChunks = 0U;
    std::size_t allocatedGpuBytes = 0U, volumetricSteadyUploadedBytes = 0U, totalSteadyUploadedBytes = 0U;
    bool shadowCascadesActive = false;
};

[[nodiscard]] inline bool waitVolumetricPlanetPaused(PlanetControl& planet, int timeoutSeconds) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(timeoutSeconds);
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pollBackgroundState());
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

[[nodiscard]] inline bool verifyVolumetricVertexPackingRoundTrip() {
    using namespace engine::surfaceVolumetricTerrain;
    using namespace render::world;
    static_assert(sizeof(VolumetricTerrainGpuVertex) == 48U);
    const std::array<glm::vec3, 5U> testNormals{{{0.0f, 1.0f, 0.0f},
                                                 glm::normalize(glm::vec3{0.82f, 0.41f, -0.39f}),
                                                 glm::normalize(glm::vec3{0.99f, 0.02f, -0.14f}),
                                                 glm::normalize(glm::vec3{-0.55f, -0.78f, 0.29f}),
                                                 {0.0f, -1.0f, 0.0f}}};
    for (std::size_t sampleIndex = 0U; sampleIndex < testNormals.size(); ++sampleIndex) {
        const float factor = static_cast<float>(sampleIndex);
        const VolumetricTerrainVertex source{
            .positionChartMeters = {12.75f * factor - 18.5f, 320.25f + 1.375f * factor, -24.5f + 7.25f * factor},
            .unitNormal = testNormals[sampleIndex],
            .linearAlbedoRgb = {0.14f + 0.16f * factor, 0.10f + 0.15f * factor, 0.08f + 0.17f * factor},
            .surfaceTemperatureKelvin = sampleIndex == 4U ? 5200.0f : (240.0f + 22.25f * factor),
            .bakedVolumetricOcclusion = 0.15f + 0.19f * factor,
            .roughness = 0.20f + 0.18f * factor,
            .wetness = sampleIndex == 4U ? 0.0f : (0.20f * factor),
            .stratigraphicBandPhase = 0.20f * factor,
            .secondaryMatterBlend = 0.15f * factor,
            .stratigraphicHeightOffsetMeters = -12.5f + 6.25f * factor,
            .fractureProximity = 0.18f * factor,
            .layerHardness = 0.25f + 0.15f * factor,
            .mantleCoverWeight = 0.12f * factor,
            .primaryMatterClass = static_cast<std::uint8_t>((sampleIndex * 3U) % 13U),
            .secondaryMatterClass = static_cast<std::uint8_t>((sampleIndex * 5U + 2U) % 13U),
            .authoritativeMoltenPlate = (sampleIndex == 4U),
        };
        const auto unpacked = unpackVolumetricTerrainGpuVertex(packVolumetricTerrainGpuVertex(source));
        const float temperatureTolerance = source.surfaceTemperatureKelvin < 4096.0f ? 0.30f : 1.5f;
        const auto within = [](float left, float right, float tolerance) noexcept {
            return std::abs(left - right) <= tolerance;
        };
        if (glm::length(source.positionChartMeters - unpacked.positionChartMeters) > 1.0e-5f ||
            glm::dot(glm::normalize(source.unitNormal), glm::normalize(unpacked.unitNormal)) < 0.99999f ||
            glm::length(source.linearAlbedoRgb - unpacked.linearAlbedoRgb) > 0.015f ||
            !within(source.surfaceTemperatureKelvin, unpacked.surfaceTemperatureKelvin, temperatureTolerance) ||
            !within(source.bakedVolumetricOcclusion, unpacked.bakedVolumetricOcclusion, 0.005f) ||
            !within(source.roughness, unpacked.roughness, 0.04f) || !within(source.wetness, unpacked.wetness, 0.04f) ||
            !within(source.stratigraphicBandPhase, unpacked.stratigraphicBandPhase, 0.04f) ||
            !within(source.stratigraphicHeightOffsetMeters, unpacked.stratigraphicHeightOffsetMeters, 1.0e-5f) ||
            !within(source.fractureProximity, unpacked.fractureProximity, 1.0e-5f) ||
            !within(source.layerHardness, unpacked.layerHardness, 1.0e-5f) ||
            !within(source.mantleCoverWeight, unpacked.mantleCoverWeight, 1.0e-5f) ||
            !within(source.secondaryMatterBlend, unpacked.secondaryMatterBlend, 0.04f) ||
            source.primaryMatterClass != unpacked.primaryMatterClass ||
            source.secondaryMatterClass != unpacked.secondaryMatterClass ||
            source.authoritativeMoltenPlate != unpacked.authoritativeMoltenPlate) {
            return false;
        }
    }
    VolumetricTerrainBrickMesh probeMesh{.vertices = std::vector<VolumetricTerrainVertex>(3U),
                                         .triangleIndices = {0U, 1U, 2U},
                                         .empty = false,
                                         .valid = true};
    std::vector<VolumetricTerrainGpuVertex> packedVertices;
    std::vector<std::uint16_t> packedIndices;
    std::uint32_t triangleIndexCount = 0U;
    if (!packVolumetricTerrainBrickMesh(probeMesh, packedVertices, packedIndices, triangleIndexCount) ||
        packedVertices.size() != 3U || triangleIndexCount != 3U || packedIndices.size() != 4U) {
        return false;
    }
    probeMesh.vertices.resize(65'536U);
    return !packVolumetricTerrainBrickMesh(probeMesh, packedVertices, packedIndices, triangleIndexCount);
}

[[nodiscard]] inline std::array<VolumetricAuditSite, 4U> selectVolumetricAuditSites(
    const engine::planetRun::Snapshot& snapshot, const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const glm::dvec3& sunDirectionUnit) {
    std::array<VolumetricAuditSite, 4U> sites{{
        {"01_cliff_canyon", {0.0, 1.0, 0.0}, 0.0, 2.2, -0.18, -1.0e9, false},
        {"02_alpine_snow_glacier", {0.0, 1.0, 0.0}, 0.0, 2.4, -0.18, -1.0e9, false},
        {"03_clay_hill_soil", {0.0, 1.0, 0.0}, 0.0, 1.8, -0.22, -1.0e9, false},
        {"04_horizon_transition", {0.0, 1.0, 0.0}, 0.0, 42.0, -0.24, -1.0e9, false},
    }};
    const auto* columns = snapshot.columns();
    if (!planetary.grid || !planetary.processFields.valid || columns == nullptr) {
        return sites;
    }
    const auto& grid = *planetary.grid;
    const auto& process = planetary.processFields;
    const std::uint32_t cellCount = grid.totalCellCount;
    const auto readClampedFraction = [&](const auto& values, std::uint32_t cellIndex) noexcept {
        return values.size() == cellCount ? std::clamp(static_cast<double>(values[cellIndex]), 0.0, 1.0) : 0.0;
    };

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const glm::dvec3 unit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        const double sunCosine = glm::dot(unit, sunDirectionUnit);
        const double temperatureKelvin = columns->surfaceTemperatureKelvin[cellIndex];
        const double waterDepth = planetary.hasAuthoritativeSurfaceWater
                                      ? static_cast<double>(planetary.hydrosphere.cellWaterDepthMeters[cellIndex])
                                      : 0.0;
        if (sunCosine < 0.34 || sunCosine > 0.86 || temperatureKelvin > 420.0 || waterDepth > 0.05) {
            continue;
        }
        const double slope = static_cast<double>(process.cellTopographicReliefSlope[cellIndex]);
        const double soilMeters = static_cast<double>(process.cellSoilThicknessMeters[cellIndex]);
        const double snowCover = std::max({readClampedFraction(process.drainage.equilibriumSnowIceFraction, cellIndex),
                                           readClampedFraction(process.drainage.equilibriumGlacierFraction, cellIndex),
                                           readClampedFraction(columns->surfaceIceFraction, cellIndex)});
        const double aridity = static_cast<double>(process.drainage.budykoAridityIndex[cellIndex]);
        const double biomass = static_cast<double>(process.cellVegetationBiomassKilogramsPerSquareMeter[cellIndex]);
        const double sideLight = 1.0 - std::abs(sunCosine - 0.54);
        glm::dvec3 uphillTangent = sunDirectionUnit - unit * sunCosine;
        double bestRise = 0.0;
        const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
            if (neighborIndex < cellCount) {
                const auto& raw = grid.cellDirections[neighborIndex];
                const glm::dvec3 neighbor{raw.coordinateX, raw.coordinateY, raw.coordinateZ};
                const glm::dvec3 tangent = (neighbor - unit) - unit * glm::dot(neighbor - unit, unit);
                const double rise =
                    planetary.cellElevationsMeters[neighborIndex] - planetary.cellElevationsMeters[cellIndex];
                if (rise > bestRise && glm::length(tangent) > 1.0e-12) {
                    bestRise = rise;
                    uphillTangent = glm::normalize(tangent);
                }
            }
        }
        const glm::dvec3 north = std::abs(unit.y) < 0.99 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{0.0, 0.0, 1.0};
        const glm::dvec3 eastAxis = glm::normalize(glm::cross(north, unit));
        const double uphillYaw = std::atan2(glm::dot(uphillTangent, eastAxis),
                                            -glm::dot(uphillTangent, glm::normalize(glm::cross(eastAxis, unit))));
        const auto updateSite = [&](std::size_t slot, double candidateScore) {
            if (candidateScore > sites[slot].score) {
                sites[slot].score = candidateScore;
                sites[slot].directionUnit = unit;
                sites[slot].yawRadians = uphillYaw;
                sites[slot].found = true;
            }
        };
        if (snowCover < 0.02 && temperatureKelvin >= 279.0) {
            updateSite(0U, slope * 6.0 + std::min(aridity, 2.5) * 1.4 - biomass * 0.4 + sideLight);
            updateSite(2U, std::min(soilMeters, 2.0) * 3.0 + std::min(biomass, 4.0) * 0.8 -
                               std::abs(slope - 0.16) * 5.0 + sideLight);
            updateSite(3U, slope * 4.0 + std::min(soilMeters, 1.5) * 1.5 + sideLight);
        }
        if (snowCover > 0.35) {
            updateSite(1U, snowCover * 5.0 + slope * 4.0 + sideLight);
        }
    }
    return sites;
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceExplorer makeLandedVolumetricExplorer(
    const glm::dvec3& upDirectionUnit, double altitudeMeters, double yawRadians, double pitchRadians) noexcept {
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    explorer.flying = altitudeMeters > 5.0;
    explorer.grounded = !explorer.flying;
    explorer.up = glm::normalize(upDirectionUnit);
    const glm::dvec3 north = std::abs(explorer.up.y) < 0.99 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{0.0, 0.0, 1.0};
    explorer.east = glm::normalize(glm::cross(north, explorer.up));
    explorer.south = glm::normalize(glm::cross(explorer.east, explorer.up));
    explorer.yawRadians = yawRadians, explorer.pitchRadians = pitchRadians, explorer.altitudeMeters = altitudeMeters;
    return explorer;
}

[[nodiscard]] inline render::world::PlanetSurfaceDrawOptions makeVolumetricDrawOptions(
    const engine::planetRun::Snapshot& snapshot, std::uint32_t widthPixels, std::uint32_t heightPixels,
    bool allowProgressiveStreaming) noexcept {
    const double surfacePressurePascals =
        snapshot.columns() ? snapshot.columns()->atmosphere.surfacePressurePascals : 0.0;
    return {.allowProgressiveChunkStreaming = allowProgressiveStreaming,
            .surfaceAtmosphericPressureScale =
                surfacePressurePascals > 100.0 ? static_cast<float>(surfacePressurePascals / 101'325.0) : 0.0f,
            .atmosphericScaleHeightMeters = 8400.0f,
            .exposureAdaptationDeltaSeconds = 0.0f,
            .depthTargetWidthPixels = widthPixels,
            .depthTargetHeightPixels = heightPixels};
}

inline void saveVolumetricAuditPng(const PresentedFrame::Surface& surface, const std::filesystem::path& directory,
                                   const char* filename) {
    if (!surface || directory.empty()) {
        return;
    }
    std::filesystem::create_directories(directory);
    const auto path = directory / filename;
    if (SDL_SavePNG(surface.get(), path.string().c_str())) {
        std::printf("[volumetric-terrain] saved %s\n", path.string().c_str());
    }
}

} // namespace derivean::application::test
