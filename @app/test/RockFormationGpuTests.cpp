// Cohesive GPU contract verification suite (833 lines) for Milestone 4B sparse 3D dual-contoured rock cities: verifies
// zero overhead outside active provinces, sunlit Adrspach sandstone 3D towers & overhang shading contrast, Ring 0-only
// clipmap directional horizon shadows, coastal submerged texel safety, sloped-canyon frustum culling, < 1.0 ms/frame
// GPU budget, progressive streaming convergence, and submission rollback safety.
#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "SurfaceLightingFixtures.hpp"

#include "planet-surface/fn/SelectVisibleRockFormationTiles.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-surface/service/RockFormationRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceRockFormations;
using namespace derivean::render::world;

constexpr double rockCityPlanetRadiusMeters = 6'371'000.0;

[[nodiscard]] float decodeHalfFloatBits(std::uint16_t halfBits) noexcept {
    const std::uint32_t signBit = static_cast<std::uint32_t>(halfBits & 0x8000U) << 16U;
    const std::uint32_t exponent = (halfBits >> 10U) & 0x1FU;
    const std::uint32_t mantissa = halfBits & 0x03FFU;
    if (exponent == 0U) {
        if (mantissa == 0U) {
            return std::bit_cast<float>(signBit);
        }
        float subnormal = static_cast<float>(mantissa) * std::ldexp(1.0f, -24);
        return signBit != 0U ? -subnormal : subnormal;
    }
    if (exponent == 31U) {
        return std::numeric_limits<float>::quiet_NaN();
    }
    const std::uint32_t singleBits = signBit | ((exponent + 112U) << 23U) | (mantissa << 13U);
    return std::bit_cast<float>(singleBits);
}

[[nodiscard]] SurfaceExplorer makeRockCityExplorer(glm::dvec2 chartMeters, double altitudeMeters, double yawRadians,
                                                   double pitchRadians, bool flying) noexcept {
    SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    explorer.chartMeters = chartMeters;
    explorer.altitudeMeters = altitudeMeters;
    explorer.yawRadians = yawRadians;
    explorer.pitchRadians = pitchRadians;
    explorer.flying = flying;
    return explorer;
}

[[nodiscard]] SurfaceRelief buildRockCityGpuTestRelief(bool activateSandstoneProvince, std::uint64_t revision) {
    auto sharedGrid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        1U, rockCityPlanetRadiusMeters);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = sharedGrid;
    const std::size_t cellCount = sharedGrid->totalCellCount;
    planetary->referenceRadiusMeters = rockCityPlanetRadiusMeters;
    planetary->characteristicCellSpacingMeters = 1.0e6;
    planetary->planetSeed = 4242U;
    planetary->sourceRunIdentity = 1U;
    planetary->sourceMatterRevision = revision;
    planetary->interpolateDelaunay = true;

    constexpr double baseElevationMeters = 100.0;
    const float brittleDamage = activateSandstoneProvince ? 0.42f : 0.0f;
    const float macroSlope = activateSandstoneProvince ? 0.03f : 0.002f;
    planetary->cellElevationsMeters.assign(cellCount, baseElevationMeters);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(baseElevationMeters));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 286.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.34f, 0.29f, 0.22f});
    planetary->cellPlasticDamages.assign(cellCount, brittleDamage);
    planetary->cellLiquidMassFractions.assign(cellCount, 0.0f);
    planetary->hasPlasticDamage = activateSandstoneProvince;

    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasActiveMultiscaleLandforms = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.referenceBaseElevationMeters = 0.0;
    fields.deformation.felsicSilicateFraction.assign(cellCount, 0.72f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, 35'000.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, brittleDamage);
    fields.deformation.signedConvergencePerSecond.assign(cellCount, 0.0f);
    fields.deformation.deviatoricShearRatePerSecond.assign(cellCount, 0.0f);
    fields.deformation.principalStrikeEast.assign(cellCount, 1.0f);
    fields.deformation.principalStrikeNorth.assign(cellCount, 0.0f);
    fields.deformation.scarpPolarityCrossStrike.assign(cellCount, 0.0f);
    fields.deformation.topographicGradientEast.assign(cellCount, macroSlope);
    fields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    fields.cellSurfaceIronMassFraction.assign(cellCount, 0.0f);
    fields.cellBasaltFreshness.assign(cellCount, 0.0f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, activateSandstoneProvince ? 180.0f : 5.0f);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, activateSandstoneProvince ? 15.0f : 2.0f);
    fields.cellCarbonateThicknessMeters.assign(cellCount, 0.0f);
    fields.cellEvaporiteThicknessMeters.assign(cellCount, 0.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, activateSandstoneProvince ? 0.90f : 0.20f);
    fields.cellMaficVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFelsicVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellGlacialErosionDepthMeters.assign(cellCount, 0.0f);
    fields.cellTopographicReliefSlope.assign(cellCount, macroSlope);
    fields.cellTopographicLaplacianPerMeter.assign(cellCount, 0.0f);
    fields.cellDrainageAreaRatio.assign(cellCount, 1.0f);
    fields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, activateSandstoneProvince ? 2.0e-8f : 1.0e-8f);
    fields.drainage.budykoAridityIndex.assign(cellCount, 1.0f);
    fields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 0.0f);
    fields.drainage.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    fields.drainage.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    fields.drainage.equilibriumGlacierFraction.assign(cellCount, 0.0f);
    fields.drainage.downhillFlowEast.assign(cellCount, 1.0f);
    fields.drainage.downhillFlowNorth.assign(cellCount, 0.0f);
    fields.aeolian.sandAccumulationPotential.assign(cellCount, 0.0f);
    fields.aeolian.deflationLagPotential.assign(cellCount, 0.0f);
    fields.aeolian.aerodynamicDragLengthMeters.assign(cellCount, 0.2f);
    fields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(baseElevationMeters);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 1U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;
    return relief;
}

struct SandstoneColumnProbe {
    double floorElevationMeters = 100.0;
    double topEnvelopeMeters = 100.0;
    double eyeSignedDistanceMeters = 10.0;
};

[[nodiscard]] SandstoneColumnProbe probeSandstoneColumn(const SurfaceExplorer& explorer,
                                                        const PlanetarySurfaceRelief& planetary,
                                                        glm::dvec2 chartMeters) noexcept {
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const glm::dvec2 slope = chartMeters / rockCityPlanetRadiusMeters;
    const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
    double floorElevationMeters = 100.0;
    static_cast<void>(
        samplePlanetarySurfaceWithHint(planetary, direction, hint, &floorElevationMeters, nullptr, nullptr, true));
    const RockFormationProvinceWeights weights =
        sampleRockFormationProvinceAtChartPoint(explorer, planetary, rockCityPlanetRadiusMeters, chartMeters, hint);
    const glm::dvec2 strikeAxisChart = projectStrikeDirectionToChartBasis(
        explorer, rockCityPlanetRadiusMeters, chartMeters, direction, weights.strikeEast, weights.strikeNorth);
    const double topEnvelopeMeters = evaluateRockFormationTopEnvelopeMeters(chartMeters, floorElevationMeters, weights,
                                                                            strikeAxisChart, planetary.planetSeed);
    const double eyeSignedDistanceMeters =
        evaluateRockFormationSignedDistanceMeters({chartMeters.x, floorElevationMeters + 2.0, chartMeters.y},
                                                  floorElevationMeters, weights, strikeAxisChart, planetary.planetSeed);
    return SandstoneColumnProbe{floorElevationMeters, topEnvelopeMeters, eyeSignedDistanceMeters};
}

[[nodiscard]] bool renderOffscreenSurfaceFrame(render::device::GraphicsDevice& graphicsDevice,
                                               OffscreenGpuReadbackTarget& target, PlanetSurfaceRenderer& renderer,
                                               const SpaceSkyTextures& skyTextures, const SurfaceExplorer& explorer,
                                               const SurfaceRelief& relief, const SpaceSkyLayout& skyLayout,
                                               bool allowProgressiveStreaming, double* gpuMillisecondsOut = nullptr) {
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    PlanetSurfaceDrawOptions options{};
    options.allowProgressiveChunkStreaming = allowProgressiveStreaming;
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.depthTargetWidthPixels = target.widthPixels();
    options.depthTargetHeightPixels = target.heightPixels();

    auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commands == nullptr) {
        return false;
    }
    const float aspectRatio = static_cast<float>(target.widthPixels()) / static_cast<float>(target.heightPixels());
    if (!renderer.draw(commands, target.colorTexture(), target.depthTexture(), skyTextures, explorer, stream,
                       rockCityPlanetRadiusMeters, aspectRatio, skyLayout, &relief, options)) {
        SDL_CancelGPUCommandBuffer(commands);
        renderer.finishSubmission(false);
        return false;
    }
    bool submitted = false;
    const bool completed = target.submitAndWait(commands, gpuMillisecondsOut, &submitted);
    renderer.finishSubmission(submitted);
    return completed;
}

[[nodiscard]] std::vector<std::uint8_t> captureOffscreenRgbBytes(const OffscreenGpuReadbackTarget& target) {
    const std::uint8_t* pixels = target.downloadAndMapPixels();
    if (pixels == nullptr) {
        return {};
    }
    std::vector<std::uint8_t> rgbBytes;
    rgbBytes.reserve(static_cast<std::size_t>(target.widthPixels()) * target.heightPixels() * 3U);
    for (std::uint32_t row = 0U; row < target.heightPixels(); ++row) {
        for (std::uint32_t column = 0U; column < target.widthPixels(); ++column) {
            const auto rgb = target.readRgb(pixels, column, row);
            rgbBytes.push_back(static_cast<std::uint8_t>(rgb[0]));
            rgbBytes.push_back(static_cast<std::uint8_t>(rgb[1]));
            rgbBytes.push_back(static_cast<std::uint8_t>(rgb[2]));
        }
    }
    target.unmapPixels();
    return rgbBytes;
}

[[nodiscard]] double computePatchMeanLuminance(const std::vector<std::uint8_t>& rgbBytes, std::uint32_t widthPixels,
                                               std::uint32_t startX, std::uint32_t startY, std::uint32_t patchWidth,
                                               std::uint32_t patchHeight) noexcept {
    double sum = 0.0;
    std::size_t sampleCount = 0U;
    for (std::uint32_t row = startY; row < startY + patchHeight; ++row) {
        for (std::uint32_t column = startX; column < startX + patchWidth; ++column) {
            const std::size_t offset = (static_cast<std::size_t>(row) * widthPixels + column) * 3U;
            if (offset + 2U >= rgbBytes.size()) {
                continue;
            }
            sum += 0.2126 * rgbBytes[offset] + 0.7152 * rgbBytes[offset + 1U] + 0.0722 * rgbBytes[offset + 2U];
            ++sampleCount;
        }
    }
    return sampleCount > 0U ? (sum / static_cast<double>(sampleCount)) : 0.0;
}

[[nodiscard]] bool verifyClipmapRingZeroInjectionAndShadows(
    render::device::GraphicsDevice& graphicsDevice, OffscreenGpuReadbackTarget& target, PlanetSurfaceRenderer& renderer,
    const SpaceSkyTextures& skyTextures, const SurfaceRelief& sandstoneRelief, const SurfaceRelief& flatRelief) {
    const SurfaceExplorer probeFrame = makeRockCityExplorer({0.0, 0.0}, 2.0, 0.0, 0.0, true);
    const PlanetarySurfaceRelief& sandstonePlanetary = *sandstoneRelief.planetaryCells;

    // 1. Direct CPU clipmap Ring 0 elevation inspection: tall sandstone towers lift Ring 0 texels >= 10 m above floor,
    //    while flat inactive plains remain flat and pay zero rock-formation overhead.
    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount> sandstoneRings{};
    SurfaceClipmapTrackingState sandstoneTracking{};
    static_cast<void>(updateSurfaceClipmapRings(sandstoneRings, sandstoneTracking, probeFrame,
                                                rockCityPlanetRadiusMeters, &sandstoneRelief, nullptr, false));
    const auto measureRingElevationSpanMeters = [](const SurfaceClipmapRingState& ring) noexcept {
        double minimumElevation = std::numeric_limits<double>::infinity();
        double maximumElevation = -std::numeric_limits<double>::infinity();
        for (std::size_t offset = 0U; offset < ring.texelsHalfFloat.size(); offset += 4U) {
            const double elevationMeters =
                ring.baseElevationMeters + static_cast<double>(decodeHalfFloatBits(ring.texelsHalfFloat[offset]));
            minimumElevation = std::min(minimumElevation, elevationMeters);
            maximumElevation = std::max(maximumElevation, elevationMeters);
        }
        return maximumElevation - minimumElevation;
    };
    const double ringZeroSpanMeters = measureRingElevationSpanMeters(sandstoneRings[0U]);
    double ringOneMaximumDeviationFromBareTerrainMeters = 0.0;
    {
        const auto& ringOne = sandstoneRings[1U];
        const double ringOneSpacingMeters = surfaceClipmapTexelSpacingsMeters[1U];
        std::uint32_t bareHint = invalidDelaunayTriangleHint;
        for (std::int64_t offsetY = 0; offsetY < static_cast<std::int64_t>(surfaceClipmapResolution); offsetY += 4) {
            const std::int64_t gridY = ringOne.originGridY + offsetY;
            const std::uint32_t texelY = static_cast<std::uint32_t>(gridY) & surfaceClipmapResolutionMask;
            const double chartSouth = (static_cast<double>(gridY) + 0.5) * ringOneSpacingMeters;
            for (std::int64_t offsetX = 0; offsetX < static_cast<std::int64_t>(surfaceClipmapResolution);
                 offsetX += 4) {
                const std::int64_t gridX = ringOne.originGridX + offsetX;
                const std::uint32_t texelX = static_cast<std::uint32_t>(gridX) & surfaceClipmapResolutionMask;
                const double chartEast = (static_cast<double>(gridX) + 0.5) * ringOneSpacingMeters;
                std::array<std::uint16_t, 4U> bareHalfs{};
                std::array<std::uint8_t, 4U> bareAlbedo{};
                sampleSurfaceClipmapTexel(&sandstoneRelief, &sandstonePlanetary, nullptr, false, probeFrame,
                                          rockCityPlanetRadiusMeters, {chartEast, chartSouth},
                                          ringOne.baseElevationMeters, bareHint, bareHalfs.data(), bareAlbedo.data(),
                                          nullptr, nullptr, false, ringOneSpacingMeters, false);
                const std::size_t texelIndex =
                    (static_cast<std::size_t>(texelY) * surfaceClipmapResolution + texelX) * 4U;
                const double ringOneElevation =
                    ringOne.baseElevationMeters +
                    static_cast<double>(decodeHalfFloatBits(ringOne.texelsHalfFloat[texelIndex]));
                const double bareElevation =
                    ringOne.baseElevationMeters + static_cast<double>(decodeHalfFloatBits(bareHalfs[0U]));
                ringOneMaximumDeviationFromBareTerrainMeters =
                    std::max(ringOneMaximumDeviationFromBareTerrainMeters, std::abs(ringOneElevation - bareElevation));
            }
        }
    }

    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount> flatRings{};
    SurfaceClipmapTrackingState flatTracking{};
    static_cast<void>(updateSurfaceClipmapRings(flatRings, flatTracking, probeFrame, rockCityPlanetRadiusMeters,
                                                &flatRelief, nullptr, false));
    const double flatRingZeroSpanMeters = measureRingElevationSpanMeters(flatRings[0U]);

    // 2. Locate an open canyon floor corridor with a tall sandstone tower directly to the East (+8..+28 m) and verify
    //    low East sunlight casts a directional Ring 0 horizon shadow across that floor vs overhead sunlight.
    glm::dvec2 shadowFloorSpot{0.0, 0.0};
    bool foundShadowFloorSpot = false;
    for (int stepZ = -12; stepZ <= 12 && !foundShadowFloorSpot; ++stepZ) {
        for (int stepX = -12; stepX <= 12 && !foundShadowFloorSpot; ++stepX) {
            const glm::dvec2 candidate{static_cast<double>(stepX) * 2.0, static_cast<double>(stepZ) * 2.0};
            const SandstoneColumnProbe center = probeSandstoneColumn(probeFrame, sandstonePlanetary, candidate);
            if (center.topEnvelopeMeters > center.floorElevationMeters + 0.5 || center.eyeSignedDistanceMeters < 1.2) {
                continue;
            }
            bool clearOverhead = true;
            for (const glm::dvec2 offset :
                 std::array<glm::dvec2, 4U>{{{1.5, 0.0}, {-1.5, 0.0}, {0.0, 1.5}, {0.0, -1.5}}}) {
                const SandstoneColumnProbe neighbor =
                    probeSandstoneColumn(probeFrame, sandstonePlanetary, candidate + offset);
                if (neighbor.topEnvelopeMeters > neighbor.floorElevationMeters + 0.5) {
                    clearOverhead = false;
                    break;
                }
            }
            if (!clearOverhead) {
                continue;
            }
            for (double eastDistance = 8.0; eastDistance <= 28.0; eastDistance += 4.0) {
                const SandstoneColumnProbe eastTower =
                    probeSandstoneColumn(probeFrame, sandstonePlanetary, candidate + glm::dvec2{eastDistance, 0.0});
                if (eastTower.topEnvelopeMeters >= eastTower.floorElevationMeters + 14.0) {
                    shadowFloorSpot = candidate;
                    foundShadowFloorSpot = true;
                    break;
                }
            }
        }
    }
    if (!foundShadowFloorSpot) {
        std::fprintf(stderr, "[rock-formations-gpu] FAILED locating canyon-floor shadow verification site.\n");
        return false;
    }

    const SurfaceExplorer floorCamera = makeRockCityExplorer(shadowFloorSpot, 4.5, 0.0, -1.48, true);
    const double overheadAngleRadians = 82.0 * std::numbers::pi / 180.0;
    const glm::dvec3 overheadSun =
        floorCamera.east * std::cos(overheadAngleRadians) + floorCamera.up * std::sin(overheadAngleRadians);
    const double lowAngleRadians = 18.0 * std::numbers::pi / 180.0;
    const glm::dvec3 lowEastSun =
        floorCamera.east * std::cos(lowAngleRadians) + floorCamera.up * std::sin(lowAngleRadians);

    if (!renderOffscreenSurfaceFrame(graphicsDevice, target, renderer, skyTextures, floorCamera, sandstoneRelief,
                                     makeDirectionalSunSkyLayout(overheadSun), false)) {
        return false;
    }
    const auto sunlitRgb = captureOffscreenRgbBytes(target);

    if (!renderOffscreenSurfaceFrame(graphicsDevice, target, renderer, skyTextures, floorCamera, sandstoneRelief,
                                     makeDirectionalSunSkyLayout(lowEastSun), false)) {
        return false;
    }
    const auto shadowedRgb = captureOffscreenRgbBytes(target);

    const std::uint32_t centerStartX = target.widthPixels() / 2U - 32U;
    const std::uint32_t centerStartY = target.heightPixels() / 2U - 32U;
    const double sunlitFloorLuminance =
        computePatchMeanLuminance(sunlitRgb, target.widthPixels(), centerStartX, centerStartY, 64U, 64U);
    const double shadowedFloorLuminance =
        computePatchMeanLuminance(shadowedRgb, target.widthPixels(), centerStartX, centerStartY, 64U, 64U);

    const bool ringOneRemainedBareTerrain = ringOneMaximumDeviationFromBareTerrainMeters <= 1.0e-3;
    const bool clipmapPassed = ringZeroSpanMeters > flatRingZeroSpanMeters + 12.0 && flatRingZeroSpanMeters < 5.0 &&
                               ringOneRemainedBareTerrain && sunlitFloorLuminance > 35.0 &&
                               shadowedFloorLuminance < sunlitFloorLuminance * 0.65;
    std::printf("  [rock-formations-gpu] clipmap-shadows ring0Span=%.2f m flat0Span=%.3f m ring1BareDev=%.4f m "
                "floorLum(sunlit=%.2f shadowed=%.2f)\n",
                ringZeroSpanMeters, flatRingZeroSpanMeters, ringOneMaximumDeviationFromBareTerrainMeters,
                sunlitFloorLuminance, shadowedFloorLuminance);
    if (!clipmapPassed) {
        std::fprintf(stderr, "[rock-formations-gpu] FAILED Ring 0 clipmap shadow casting or Ring 1 isolation.\n");
    }
    return clipmapPassed;
}

[[nodiscard]] bool verifyCoastalTexelAndSlopedCanyonCulling() {
    // 1. Submerged coastal water texel (solidBed = -10 m, waterSurface = 0 m) must NOT emit a phantom sea-cliff spike.
    SurfaceRelief coastalRelief = buildRockCityGpuTestRelief(false, 21U);
    auto coastalPlanetary = std::make_shared<PlanetarySurfaceRelief>(*coastalRelief.planetaryCells);
    const std::size_t cellCount = coastalPlanetary->cellElevationsMeters.size();
    coastalPlanetary->cellElevationsMeters.assign(cellCount, -10.0);
    coastalPlanetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-10.0));
    coastalPlanetary->hasAuthoritativeSurfaceWater = true;
    coastalPlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 10.0f);
    coastalPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    coastalPlanetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 2.5f);
    coastalPlanetary->processFields.cellCarbonateThicknessMeters.assign(cellCount, 120.0f);
    coastalPlanetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.90f);
    coastalPlanetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.12f);
    coastalPlanetary->processFields.deformation.topographicGradientEast.assign(cellCount, 0.12f);
    refreshPlanetarySurfaceReliefBounds(*coastalPlanetary);
    coastalRelief.planetaryCells = coastalPlanetary;

    const SurfaceExplorer coastalProbe = makeRockCityExplorer({0.0, 0.0}, 10.0, 0.0, 0.0, true);
    std::uint32_t hint = invalidDelaunayTriangleHint;
    double maximumCoastalSampledElevationMeters = -1.0e6;
    for (int sampleZ = -4; sampleZ <= 4; ++sampleZ) {
        for (int sampleX = -4; sampleX <= 4; ++sampleX) {
            std::array<std::uint16_t, 4U> halfs{};
            std::array<std::uint8_t, 4U> albedo{};
            sampleSurfaceClipmapTexel(&coastalRelief, coastalPlanetary.get(), nullptr, false, coastalProbe,
                                      rockCityPlanetRadiusMeters,
                                      {static_cast<double>(sampleX) * 4.0, static_cast<double>(sampleZ) * 4.0}, 0.0,
                                      hint, halfs.data(), albedo.data(), nullptr, nullptr, false, 4.0, true);
            maximumCoastalSampledElevationMeters =
                std::max(maximumCoastalSampledElevationMeters, static_cast<double>(decodeHalfFloatBits(halfs[0U])));
        }
    }
    const bool submergedCoastalSafe = maximumCoastalSampledElevationMeters <= 0.25;

    // 2. Sloped canyon frustum culling: observer at canyon bottom looking up at an elevated rim 140 m East (+85 m high)
    //    must keep rim tiles inside the frustum both before first build and after cache residency.
    constexpr double canyonPlanetRadiusMeters = 20'000.0;
    const auto canyonGrid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, canyonPlanetRadiusMeters);
    SurfaceRelief canyonRelief = buildRockCityGpuTestRelief(true, 22U);
    auto canyonPlanetary = std::make_shared<PlanetarySurfaceRelief>(*canyonRelief.planetaryCells);
    canyonPlanetary->grid = canyonGrid;
    canyonPlanetary->referenceRadiusMeters = canyonPlanetRadiusMeters;
    const std::size_t canyonCellCount = canyonGrid->totalCellCount;
    canyonPlanetary->cellElevationsMeters.resize(canyonCellCount);
    canyonPlanetary->cellColumns.resize(canyonCellCount);
    for (std::size_t index = 0U; index < canyonCellCount; ++index) {
        const double elevation = 100.0 + 12'000.0 * canyonGrid->cellDirections[index].coordinateX;
        canyonPlanetary->cellElevationsMeters[index] = elevation;
        canyonPlanetary->cellColumns[index] = makeSurfaceVoxelColumn(elevation);
    }
    auto resizeProcessField = [canyonCellCount](auto& vector, auto value) {
        vector.assign(canyonCellCount, value);
    };
    resizeProcessField(canyonPlanetary->cellSurfaceTemperaturesKelvin, 286.0f);
    resizeProcessField(canyonPlanetary->cellMatteAlbedoRgb, glm::vec3{0.34f, 0.29f, 0.22f});
    resizeProcessField(canyonPlanetary->cellPlasticDamages, 0.42f);
    resizeProcessField(canyonPlanetary->cellLiquidMassFractions, 0.0f);
    auto& fields = canyonPlanetary->processFields;
    resizeProcessField(fields.deformation.felsicSilicateFraction, 0.72f);
    resizeProcessField(fields.deformation.crustalThicknessMeters, 35'000.0f);
    resizeProcessField(fields.deformation.maximumIncidentEdgeDamage, 0.42f);
    resizeProcessField(fields.deformation.signedConvergencePerSecond, 0.0f);
    resizeProcessField(fields.deformation.deviatoricShearRatePerSecond, 0.0f);
    resizeProcessField(fields.deformation.principalStrikeEast, 1.0f);
    resizeProcessField(fields.deformation.principalStrikeNorth, 0.0f);
    resizeProcessField(fields.deformation.scarpPolarityCrossStrike, 0.0f);
    resizeProcessField(fields.deformation.topographicGradientEast, 0.60f);
    resizeProcessField(fields.deformation.topographicGradientNorth, 0.0f);
    resizeProcessField(fields.cellSurfaceIronMassFraction, 0.0f);
    resizeProcessField(fields.cellBasaltFreshness, 0.0f);
    resizeProcessField(fields.cellCoarseSiliciclasticThicknessMeters, 180.0f);
    resizeProcessField(fields.cellFineSiliciclasticThicknessMeters, 15.0f);
    resizeProcessField(fields.cellCarbonateThicknessMeters, 0.0f);
    resizeProcessField(fields.cellEvaporiteThicknessMeters, 0.0f);
    resizeProcessField(fields.cellSedimentLithificationFraction, 0.90f);
    resizeProcessField(fields.cellMaficVolcanicEdificeThicknessMeters, 0.0f);
    resizeProcessField(fields.cellFelsicVolcanicEdificeThicknessMeters, 0.0f);
    resizeProcessField(fields.cellGlacialErosionDepthMeters, 0.0f);
    resizeProcessField(fields.cellTopographicReliefSlope, 0.60f);
    resizeProcessField(fields.cellTopographicLaplacianPerMeter, 0.0f);
    resizeProcessField(fields.cellDrainageAreaRatio, 1.0f);
    resizeProcessField(fields.drainage.grossPrecipitationMetersPerSecond, 2.0e-8f);
    resizeProcessField(fields.drainage.budykoAridityIndex, 1.0f);
    resizeProcessField(fields.drainage.runoffDischargeCubicMetersPerSecond, 0.0f);
    resizeProcessField(fields.drainage.closedBasinEvaporiteIndex, 0.0f);
    resizeProcessField(fields.drainage.equilibriumSnowIceFraction, 0.0f);
    resizeProcessField(fields.drainage.equilibriumGlacierFraction, 0.0f);
    resizeProcessField(fields.drainage.downhillFlowEast, 1.0f);
    resizeProcessField(fields.drainage.downhillFlowNorth, 0.0f);
    resizeProcessField(fields.aeolian.sandAccumulationPotential, 0.0f);
    resizeProcessField(fields.aeolian.deflationLagPotential, 0.0f);
    resizeProcessField(fields.aeolian.aerodynamicDragLengthMeters, 0.2f);
    resizeProcessField(fields.surfaceWind.windSpeedTenMetersPerSecond, 4.0f);
    resizeProcessField(fields.surfaceWind.windEastMetersPerSecond, 4.0f);
    resizeProcessField(fields.surfaceWind.windNorthMetersPerSecond, 0.0f);
    refreshPlanetarySurfaceReliefBounds(*canyonPlanetary);
    canyonRelief.planetaryCells = canyonPlanetary;

    SurfaceExplorer canyonExplorer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    canyonExplorer.flying = false;
    canyonExplorer.altitudeMeters = 0.0;
    canyonExplorer.yawRadians = 0.5 * std::numbers::pi;
    canyonExplorer.pitchRadians = 0.52;
    const SurfaceExplorerView canyonView =
        readSurfaceExplorerView(canyonExplorer, canyonPlanetRadiusMeters, &canyonRelief);
    RockFormationMeshCache cullingCache{512U};
    std::vector<RockFormationTileKey> coldSelectedKeys;
    const double tangentHalfAngle = std::tan(0.5 * 62.0 * std::numbers::pi / 180.0);
    selectVisibleRockFormationTileKeys(canyonExplorer, canyonView, canyonPlanetRadiusMeters, 16.0 / 9.0,
                                       tangentHalfAngle, *canyonPlanetary, 22U, cullingCache, 512U, coldSelectedKeys);
    bool foundHighRimCold = false;
    RockFormationTileKey rimTileKey{};
    for (const RockFormationTileKey& key : coldSelectedKeys) {
        if (key.tileIndexX >= 7) {
            foundHighRimCold = true;
            rimTileKey = key;
            break;
        }
    }
    bool foundHighRimResident = false;
    if (foundHighRimCold) {
        const auto rimTile = cullingCache.acquireTileSynchronously(canyonExplorer, *canyonPlanetary,
                                                                   canyonPlanetRadiusMeters, rimTileKey);
        std::vector<RockFormationTileKey> warmSelectedKeys;
        selectVisibleRockFormationTileKeys(canyonExplorer, canyonView, canyonPlanetRadiusMeters, 16.0 / 9.0,
                                           tangentHalfAngle, *canyonPlanetary, 22U, cullingCache, 512U,
                                           warmSelectedKeys);
        const RockFormationFrustumPlanes canyonFrustum =
            buildRockFormationFrustumPlanes(canyonView, tangentHalfAngle, 16.0 / 9.0);
        foundHighRimResident = rimTile != nullptr &&
                               std::ranges::find(warmSelectedKeys, rimTileKey) != warmSelectedKeys.end() &&
                               isRockFormationResidentTileInFrustum(canyonFrustum, canyonView.eyeMeters,
                                                                    canyonPlanetRadiusMeters, *rimTile);
    }
    const bool passed = submergedCoastalSafe && foundHighRimCold && foundHighRimResident;
    std::printf("  [rock-formations-gpu] coastal-and-canyon-culling %s submergedMax=%.3f m coldRim=%d warmRim=%d\n",
                passed ? "PASS" : "FAIL", maximumCoastalSampledElevationMeters, foundHighRimCold ? 1 : 0,
                foundHighRimResident ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifySubmissionRollbackAndStreaming(render::device::GraphicsDevice& graphicsDevice,
                                                        OffscreenGpuReadbackTarget& target,
                                                        const SpaceSkyTextures& skyTextures,
                                                        const SurfaceExplorer& viewExplorer,
                                                        const SurfaceRelief& sandstoneRelief,
                                                        const SpaceSkyLayout& skyLayout) {
    // 1. Failed-submission rollback + pixel-exact retry recovery.
    PlanetSurfaceRenderer rollbackRenderer{};
    PlanetSurfaceRenderer referenceRenderer{};
    if (!rollbackRenderer.initialize(graphicsDevice) || !referenceRenderer.initialize(graphicsDevice)) {
        return false;
    }

    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, viewExplorer.chartMeters, viewExplorer.altitudeMeters);
    PlanetSurfaceDrawOptions synchronousOptions{};
    synchronousOptions.allowProgressiveChunkStreaming = false;
    synchronousOptions.exposureAdaptationDeltaSeconds = 0.0f;
    synchronousOptions.depthTargetWidthPixels = target.widthPixels();
    synchronousOptions.depthTargetHeightPixels = target.heightPixels();
    const float aspectRatio = static_cast<float>(target.widthPixels()) / static_cast<float>(target.heightPixels());

    auto* canceledCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (canceledCommands == nullptr ||
        !rollbackRenderer.draw(canceledCommands, target.colorTexture(), target.depthTexture(), skyTextures,
                               viewExplorer, stream, rockCityPlanetRadiusMeters, aspectRatio, skyLayout,
                               &sandstoneRelief, synchronousOptions)) {
        if (canceledCommands != nullptr) {
            SDL_CancelGPUCommandBuffer(canceledCommands);
        }
        rollbackRenderer.finishSubmission(false);
        return false;
    }
    SDL_CancelGPUCommandBuffer(canceledCommands);
    rollbackRenderer.finishSubmission(false);
    const bool rolledBackCleanly = rollbackRenderer.visibleRockFormationTileCount() == 0U &&
                                   rollbackRenderer.uploadedRockFormationTriangleCount() == 0U;

    if (!renderOffscreenSurfaceFrame(graphicsDevice, target, rollbackRenderer, skyTextures, viewExplorer,
                                     sandstoneRelief, skyLayout, false)) {
        return false;
    }
    const auto recoveredRgb = captureOffscreenRgbBytes(target);
    const std::size_t recoveredTiles = rollbackRenderer.visibleRockFormationTileCount();
    const std::uint32_t recoveredTriangles = rollbackRenderer.uploadedRockFormationTriangleCount();

    if (!renderOffscreenSurfaceFrame(graphicsDevice, target, referenceRenderer, skyTextures, viewExplorer,
                                     sandstoneRelief, skyLayout, false)) {
        return false;
    }
    const auto referenceRgb = captureOffscreenRgbBytes(target);
    int maximumChannelDifference = 0;
    if (recoveredRgb.size() == referenceRgb.size()) {
        for (std::size_t index = 0U; index < recoveredRgb.size(); ++index) {
            maximumChannelDifference =
                std::max(maximumChannelDifference,
                         std::abs(static_cast<int>(recoveredRgb[index]) - static_cast<int>(referenceRgb[index])));
        }
    } else {
        maximumChannelDifference = 255;
    }

    // 2. Progressive streaming mode starts bounded (hasPendingProgressiveChunks == true) and converges cleanly.
    PlanetSurfaceRenderer streamingRenderer{};
    if (!streamingRenderer.initialize(graphicsDevice)) {
        return false;
    }
    bool sawPendingProgressive = false;
    int convergenceFrames = 0;
    for (int frameIndex = 0; frameIndex < 256; ++frameIndex) {
        if (!renderOffscreenSurfaceFrame(graphicsDevice, target, streamingRenderer, skyTextures, viewExplorer,
                                         sandstoneRelief, skyLayout, true)) {
            return false;
        }
        if (frameIndex == 0 && streamingRenderer.hasPendingProgressiveChunks()) {
            sawPendingProgressive = true;
        }
        if (!streamingRenderer.hasPendingProgressiveChunks()) {
            convergenceFrames = frameIndex + 1;
            break;
        }
    }

    const bool passed = rolledBackCleanly && recoveredTiles > 0U &&
                        recoveredTiles == referenceRenderer.visibleRockFormationTileCount() &&
                        recoveredTriangles == referenceRenderer.uploadedRockFormationTriangleCount() &&
                        maximumChannelDifference == 0 && sawPendingProgressive && convergenceFrames > 1 &&
                        streamingRenderer.visibleRockFormationTileCount() == recoveredTiles;
    std::printf("  [rock-formations-gpu] rollback-streaming rolledBack=%d maxChannelDiff=%d tiles=%zu tris=%u "
                "streamConvergedFrames=%d\n",
                rolledBackCleanly ? 1 : 0, maximumChannelDifference, recoveredTiles, recoveredTriangles,
                convergenceFrames);
    if (!passed) {
        std::fprintf(stderr, "[rock-formations-gpu] FAILED submission rollback or progressive streaming check.\n");
    }
    return passed;
}

[[nodiscard]] bool verifyCameraRotationZeroGpuReupload(render::device::GraphicsDevice& graphicsDevice,
                                                       OffscreenGpuReadbackTarget& target,
                                                       const SurfaceRelief& sandstoneRelief) {
    RockFormationRenderer rotationRenderer{};
    if (!rotationRenderer.initialize(graphicsDevice)) {
        return false;
    }
    core::WorkQueue workerQueue{4U};
    const float aspectRatio = static_cast<float>(target.widthPixels()) / static_cast<float>(target.heightPixels());

    const auto prepareAndSubmitOrientation = [&](double yawRadians, double pitchRadians,
                                                 std::size_t& uploadedBytesOut) -> bool {
        const SurfaceExplorer cameraExplorer = makeRockCityExplorer({0.0, 0.0}, 14.0, yawRadians, pitchRadians, true);
        const SurfaceExplorerView cameraView =
            readSurfaceExplorerView(cameraExplorer, rockCityPlanetRadiusMeters, &sandstoneRelief);
        auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        if (!rotationRenderer.prepareAndUpload(commands, cameraExplorer, cameraView, rockCityPlanetRadiusMeters,
                                               aspectRatio, &sandstoneRelief, &workerQueue, false, uploadedBytesOut)) {
            SDL_CancelGPUCommandBuffer(commands);
            rotationRenderer.finishSubmission(false);
            return false;
        }
        bool submitted = false;
        const bool completed = target.submitAndWait(commands, nullptr, &submitted);
        rotationRenderer.finishSubmission(submitted);
        return completed;
    };

    // Warm the full 360-degree neighborhood across 8 overlapping 45-degree headings so all in-range tiles are resident.
    std::size_t warmupUploadedBytes = 0U;
    for (int headingIndex = 0; headingIndex < 8; ++headingIndex) {
        const double yawRadians = static_cast<double>(headingIndex) * (0.25 * std::numbers::pi);
        if (!prepareAndSubmitOrientation(yawRadians, -0.22, warmupUploadedBytes)) {
            return false;
        }
    }
    const std::size_t residentTiles = rotationRenderer.residentCachedTileCount();
    const std::uint32_t uploadedTriangles = rotationRenderer.uploadedTriangleCount();

    // Sweep 360 degrees across 12 intermediate headings plus zenith sky look-up and return: must upload 0 bytes.
    std::size_t rotationUploadedBytes = 0U;
    std::size_t minimumHorizonVisibleTiles = std::numeric_limits<std::size_t>::max();
    std::size_t maximumHorizonVisibleTiles = 0U;
    std::size_t firstHorizonVisibleTiles = 0U;
    bool allHorizonBatchesNonEmpty = true;
    for (int stepIndex = 0; stepIndex < 12; ++stepIndex) {
        const double yawRadians = (static_cast<double>(stepIndex) + 0.5) * (std::numbers::pi / 6.0);
        if (!prepareAndSubmitOrientation(yawRadians, -0.22, rotationUploadedBytes)) {
            return false;
        }
        const std::size_t visibleTiles = rotationRenderer.visibleTileCount();
        if (stepIndex == 0) {
            firstHorizonVisibleTiles = visibleTiles;
        }
        minimumHorizonVisibleTiles = std::min(minimumHorizonVisibleTiles, visibleTiles);
        maximumHorizonVisibleTiles = std::max(maximumHorizonVisibleTiles, visibleTiles);
        allHorizonBatchesNonEmpty = allHorizonBatchesNonEmpty && rotationRenderer.drawBatchCount() > 0U;
    }

    if (!prepareAndSubmitOrientation(std::numbers::pi / 12.0, 1.48, rotationUploadedBytes)) {
        return false;
    }
    const std::size_t zenithVisibleTiles = rotationRenderer.visibleTileCount();
    const std::uint32_t zenithUploadedTriangles = rotationRenderer.uploadedTriangleCount();

    if (!prepareAndSubmitOrientation(std::numbers::pi / 12.0, -0.22, rotationUploadedBytes)) {
        return false;
    }
    const std::size_t restoredHorizonVisibleTiles = rotationRenderer.visibleTileCount();

    const bool passed =
        warmupUploadedBytes > 0U && residentTiles > 0U && uploadedTriangles > 10'000U && rotationUploadedBytes == 0U &&
        minimumHorizonVisibleTiles > 0U && maximumHorizonVisibleTiles < residentTiles && allHorizonBatchesNonEmpty &&
        zenithVisibleTiles < minimumHorizonVisibleTiles / 4U && zenithUploadedTriangles == uploadedTriangles &&
        restoredHorizonVisibleTiles == firstHorizonVisibleTiles;
    std::printf("  [rock-formations-gpu] camera-rotation-zero-upload %s resident=%zu visibleHorizon=[%zu..%zu] "
                "zenithVisible=%zu rotationUpload=%zu B\n",
                passed ? "PASS" : "FAIL", residentTiles, minimumHorizonVisibleTiles, maximumHorizonVisibleTiles,
                zenithVisibleTiles, rotationUploadedBytes);
    if (!passed) {
        std::fprintf(stderr, "[rock-formations-gpu] FAILED 360-degree camera-rotation zero-GPU-upload contract.\n");
    }
    return passed;
}

} // namespace

bool verifyRockFormationsGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (graphicsDevice.deviceHandle() == nullptr) {
        return false;
    }

    constexpr std::uint32_t inspectionWidthPixels = 640U;
    constexpr std::uint32_t inspectionHeightPixels = 360U;
    OffscreenGpuReadbackTarget inspectionTarget{};
    PlanetSurfaceRenderer renderer{};
    SpaceSkyTextures skyTextures{};
    if (!inspectionTarget.initialize(graphicsDevice, inspectionWidthPixels, inspectionHeightPixels, true) ||
        !renderer.initialize(graphicsDevice) || !skyTextures.initialize(graphicsDevice)) {
        return false;
    }

    const SurfaceRelief flatRelief = buildRockCityGpuTestRelief(false, 10U);
    const SurfaceRelief sandstoneRelief = buildRockCityGpuTestRelief(true, 11U);

    // Oblique view across dense sandstone rock city towers illuminated by a 34-degree sun for strong lit/shaded relief.
    const SurfaceExplorer obliqueExplorer = makeRockCityExplorer({0.0, 0.0}, 14.0, 0.35, -0.22, true);
    const double sunElevationRadians = 34.0 * std::numbers::pi / 180.0;
    const glm::dvec3 obliqueSun = glm::normalize(obliqueExplorer.east * std::cos(sunElevationRadians) * 0.85 -
                                                 obliqueExplorer.south * std::cos(sunElevationRadians) * 0.52 +
                                                 obliqueExplorer.up * std::sin(sunElevationRadians));
    const SpaceSkyLayout obliqueSky = makeDirectionalSunSkyLayout(obliqueSun);

    // 1. Zero-overhead inactive province check.
    if (!renderOffscreenSurfaceFrame(graphicsDevice, inspectionTarget, renderer, skyTextures, obliqueExplorer,
                                     flatRelief, obliqueSky, false)) {
        return false;
    }
    const bool zeroOverheadInactive =
        renderer.visibleRockFormationTileCount() == 0U && renderer.uploadedRockFormationTriangleCount() == 0U;
    const auto bareRgb = captureOffscreenRgbBytes(inspectionTarget);

    // 2. Dense 3D Adrspach sandstone rock city render + steady-frame zero re-upload + visual contrast vs bare terrain.
    if (!renderOffscreenSurfaceFrame(graphicsDevice, inspectionTarget, renderer, skyTextures, obliqueExplorer,
                                     sandstoneRelief, obliqueSky, false)) {
        return false;
    }
    const std::size_t activeVisibleTiles = renderer.visibleRockFormationTileCount();
    const std::uint32_t activeTriangles = renderer.uploadedRockFormationTriangleCount();
    const auto rockCityRgb = captureOffscreenRgbBytes(inspectionTarget);

    if (!renderOffscreenSurfaceFrame(graphicsDevice, inspectionTarget, renderer, skyTextures, obliqueExplorer,
                                     sandstoneRelief, obliqueSky, false)) {
        return false;
    }
    const std::size_t steadyReuploadedBytes = renderer.lastUploadedGeometryBytes();

    double meanAbsoluteLuminanceDelta = 0.0;
    std::vector<double> lowerFrameLuminances;
    lowerFrameLuminances.reserve(static_cast<std::size_t>(inspectionWidthPixels) * (inspectionHeightPixels / 2U));
    if (bareRgb.size() == rockCityRgb.size() && !bareRgb.empty()) {
        double sumDelta = 0.0;
        const std::size_t pixelCount = bareRgb.size() / 3U;
        for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
            const std::size_t offset = pixelIndex * 3U;
            const double bareLuminance =
                0.2126 * bareRgb[offset] + 0.7152 * bareRgb[offset + 1U] + 0.0722 * bareRgb[offset + 2U];
            const double rockLuminance =
                0.2126 * rockCityRgb[offset] + 0.7152 * rockCityRgb[offset + 1U] + 0.0722 * rockCityRgb[offset + 2U];
            sumDelta += std::abs(rockLuminance - bareLuminance);
            if (pixelIndex >= pixelCount / 2U) {
                lowerFrameLuminances.push_back(rockLuminance);
            }
        }
        meanAbsoluteLuminanceDelta = sumDelta / static_cast<double>(pixelCount);
    }
    std::ranges::sort(lowerFrameLuminances);
    const double tenthPercentileLuminance =
        !lowerFrameLuminances.empty() ? lowerFrameLuminances[lowerFrameLuminances.size() / 10U] : 0.0;
    const double ninetyFifthPercentileLuminance =
        !lowerFrameLuminances.empty() ? lowerFrameLuminances[(lowerFrameLuminances.size() * 95U) / 100U] : 0.0;
    const double rockCityContrastSpan = ninetyFifthPercentileLuminance - tenthPercentileLuminance;

    const bool sandstoneRenderPassed = activeVisibleTiles > 0U && activeTriangles > 10'000U &&
                                       steadyReuploadedBytes == 0U && meanAbsoluteLuminanceDelta > 6.0 &&
                                       rockCityContrastSpan > 25.0;
    std::printf("  [rock-formations-gpu] sandstone-render inactiveZero=%d tiles=%zu tris=%u steadyUpload=%zu B "
                "deltaVsBare=%.2f contrast(p95-p10)=%.2f\n",
                zeroOverheadInactive ? 1 : 0, activeVisibleTiles, activeTriangles, steadyReuploadedBytes,
                meanAbsoluteLuminanceDelta, rockCityContrastSpan);
    if (!zeroOverheadInactive || !sandstoneRenderPassed) {
        std::fprintf(stderr, "[rock-formations-gpu] FAILED zero-overhead or sandstone 3D render contract.\n");
        return false;
    }

    // 3. Ring 0 clipmap shadow injection, Ring 1 isolation, coastal submerged safety, and sloped-canyon culling.
    if (!verifyClipmapRingZeroInjectionAndShadows(graphicsDevice, inspectionTarget, renderer, skyTextures,
                                                  sandstoneRelief, flatRelief) ||
        !verifyCoastalTexelAndSlopedCanyonCulling()) {
        return false;
    }

    // 4. GPU frame-time budget at 1280x720: measure pipelined steady-state P0 GPU frame time (8 back-to-back frames
    //    per sample so Apple Silicon GPU DVFS locks cleanly at full clock without per-frame fence-sleep bubbles).
    OffscreenGpuReadbackTarget benchmarkTarget{};
    PlanetSurfaceRenderer bareBenchmarkRenderer{};
    PlanetSurfaceRenderer rockBenchmarkRenderer{};
    if (!benchmarkTarget.initialize(graphicsDevice, 1280U, 720U, true) ||
        !bareBenchmarkRenderer.initialize(graphicsDevice) || !rockBenchmarkRenderer.initialize(graphicsDevice)) {
        return false;
    }
    SurfaceChunkStream benchmarkStream{};
    updateSurfaceChunkStream(benchmarkStream, obliqueExplorer.chartMeters, obliqueExplorer.altitudeMeters);
    PlanetSurfaceDrawOptions benchmarkOptions{};
    benchmarkOptions.allowProgressiveChunkStreaming = false;
    benchmarkOptions.exposureAdaptationDeltaSeconds = 0.0f;
    benchmarkOptions.depthTargetWidthPixels = benchmarkTarget.widthPixels();
    benchmarkOptions.depthTargetHeightPixels = benchmarkTarget.heightPixels();
    const float benchmarkAspectRatio =
        static_cast<float>(benchmarkTarget.widthPixels()) / static_cast<float>(benchmarkTarget.heightPixels());

    const auto measurePipelinedBatchMilliseconds = [&](PlanetSurfaceRenderer& benchmarkRenderer,
                                                       const SurfaceRelief& benchmarkRelief, int frameCount) -> double {
        SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
        SDL_GPUFence* lastFence = nullptr;
        const auto started = std::chrono::steady_clock::now();
        for (int frameIndex = 0; frameIndex < frameCount; ++frameIndex) {
            auto* commands = SDL_AcquireGPUCommandBuffer(gpuDevice);
            if (commands == nullptr ||
                !benchmarkRenderer.draw(commands, benchmarkTarget.colorTexture(), benchmarkTarget.depthTexture(),
                                        skyTextures, obliqueExplorer, benchmarkStream, rockCityPlanetRadiusMeters,
                                        benchmarkAspectRatio, obliqueSky, &benchmarkRelief, benchmarkOptions)) {
                if (commands != nullptr) {
                    SDL_CancelGPUCommandBuffer(commands);
                }
                benchmarkRenderer.finishSubmission(false);
                if (lastFence != nullptr) {
                    SDL_ReleaseGPUFence(gpuDevice, lastFence);
                }
                return 999.0;
            }
            if (frameIndex + 1 == frameCount) {
                lastFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
                benchmarkRenderer.finishSubmission(lastFence != nullptr);
            } else {
                const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
                benchmarkRenderer.finishSubmission(submitted);
                if (!submitted) {
                    return 999.0;
                }
            }
        }
        if (lastFence == nullptr || !SDL_WaitForGPUFences(gpuDevice, true, &lastFence, 1U)) {
            if (lastFence != nullptr) {
                SDL_ReleaseGPUFence(gpuDevice, lastFence);
            }
            return 999.0;
        }
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        SDL_ReleaseGPUFence(gpuDevice, lastFence);
        return elapsedMilliseconds / static_cast<double>(frameCount);
    };

    // Warm up caches and lock GPU clocks to P0 before recording interleaved pipelined batches.
    if (measurePipelinedBatchMilliseconds(bareBenchmarkRenderer, flatRelief, 4) > 500.0 ||
        measurePipelinedBatchMilliseconds(rockBenchmarkRenderer, sandstoneRelief, 4) > 500.0 ||
        measurePipelinedBatchMilliseconds(rockBenchmarkRenderer, sandstoneRelief, 24) > 500.0) {
        return false;
    }
    std::array<double, 9U> bareSamples{};
    std::array<double, 9U> rockSamples{};
    for (std::size_t sampleIndex = 0U; sampleIndex < bareSamples.size(); ++sampleIndex) {
        bareSamples[sampleIndex] = measurePipelinedBatchMilliseconds(bareBenchmarkRenderer, flatRelief, 8);
        rockSamples[sampleIndex] = measurePipelinedBatchMilliseconds(rockBenchmarkRenderer, sandstoneRelief, 8);
    }
    std::ranges::sort(bareSamples);
    std::ranges::sort(rockSamples);
    const double bareBestGpuMilliseconds = bareSamples.front();
    const double rockCityBestGpuMilliseconds = rockSamples.front();
    const double bareMedianGpuMilliseconds = bareSamples[bareSamples.size() / 2U];
    const double rockCityMedianGpuMilliseconds = rockSamples[rockSamples.size() / 2U];
    const double rockCityGpuDeltaMilliseconds = rockCityBestGpuMilliseconds - bareBestGpuMilliseconds;
    const bool frameBudgetPassed = rockCityGpuDeltaMilliseconds < 1.0 &&
                                   bareBenchmarkRenderer.visibleRockFormationTileCount() == 0U &&
                                   rockBenchmarkRenderer.visibleRockFormationTileCount() > 0U;
    std::printf(
        "  [rock-formations-gpu] perf-1280x720 bare(best=%.3f med=%.3f) ms rockCity(best=%.3f med=%.3f) ms "
        "bestDelta=%+.3f ms (tiles=%zu tris=%u encode=%.3f ms)\n",
        bareBestGpuMilliseconds, bareMedianGpuMilliseconds, rockCityBestGpuMilliseconds, rockCityMedianGpuMilliseconds,
        rockCityGpuDeltaMilliseconds, rockBenchmarkRenderer.visibleRockFormationTileCount(),
        rockBenchmarkRenderer.uploadedRockFormationTriangleCount(), rockBenchmarkRenderer.lastGpuEncodeMilliseconds());
    if (!frameBudgetPassed) {
        std::fprintf(stderr, "[rock-formations-gpu] FAILED < 1.0 ms/frame GPU budget (delta=%.3f ms).\n",
                     rockCityGpuDeltaMilliseconds);
        return false;
    }

    // 5. Failed-submission rollback safety, progressive streaming convergence, and 360-degree camera-rotation
    // zero-upload.
    return verifySubmissionRollbackAndStreaming(graphicsDevice, inspectionTarget, skyTextures, obliqueExplorer,
                                                sandstoneRelief, obliqueSky) &&
           verifyCameraRotationZeroGpuReupload(graphicsDevice, inspectionTarget, sandstoneRelief);
}

} // namespace derivean::application::test
