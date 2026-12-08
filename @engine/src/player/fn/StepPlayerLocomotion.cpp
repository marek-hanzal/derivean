// Player movement controller (1303 lines). Walking, swimming, flying and teleporting share the
// surface probe, locomotion state and anchor-relative camera position.
#include "player/fn/StepPlayerLocomotion.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <glm/geometric.hpp>

namespace derivean::engine::player {

namespace {

// Continuous Archimedes buoyancy parameters (Archimedes, On Floating Bodies):
// Avatar mean density 680 kg/m^3 over 1.78 m collision height yields ~0.42 m equilibrium draft in
// ~2900 kg/m^3 silicate magma (+1.20 m eye clearance) and ~1.21 m draft in ~1000 kg/m^3 water (+0.41 m eye clearance).
constexpr float kAvatarReferenceDensityKilogramsPerCubicMeter = 680.0f;
constexpr float kAvatarCollisionHeightMeters = 1.78f;
constexpr float kMinimumFluidDensityKilogramsPerCubicMeter = 100.0f;
constexpr float kMaximumFluidDensityKilogramsPerCubicMeter = 25000.0f;
constexpr float kMaximumBuoyancyAccelerationRatio = 2.6f;
constexpr float kProbeReadbackLatencySeconds = 0.055f;
constexpr float kMaximumWaveRiseLeadMeters = 2.0f;
constexpr float kCameraSurfaceNearPlaneClearanceMeters = 0.16f;
constexpr float kLiquidSurfaceSeparationThresholdMeters = 0.05f;
constexpr float kSwimVerticalSpeedMetersPerSecond = 3.1f;
constexpr float kSwimSprintVerticalSpeedMetersPerSecond = 4.4f;
constexpr float kFlyFloorClearanceMeters = 0.18f;
constexpr float kFlyCliffThresholdAboveFeetMeters = 0.50f;
constexpr float kSweepMaxSubstepMeters = 0.05f;
constexpr float kNearGroundFinePatchHeightMeters = 15.0f;
constexpr float kNearGroundProbeLatencyMarginMeters = 0.18f;
// Fine +/-2.0 m patch half-span minus 0.32 m capsule radius minus 0.18 m 1-frame latency margin = 1.50 m/frame.
constexpr float kNearGroundFineStepCapMeters =
    gpu::kGpuSurfaceProbeFinePatchHalfSpanMeters - kPlayerCapsuleRadiusMeters - kNearGroundProbeLatencyMarginMeters;
// Coarse +/-16.0 m max-pooled patch half-span minus 0.32 m capsule radius = 15.68 m/frame.
// Keeps the circular capsule 100% inside verified coarse coverage AND bounds sweepCapsuleHorizontal substep
// size to <= 15.68 / 256 = 0.06125 m (< 0.5 * 0.125 m D0 voxel), preventing thin-cliff tunneling (#120).
constexpr float kCoarsePatchVerifiedStepCapMeters =
    gpu::kGpuSurfaceProbeCoarsePatchHalfSpanMeters - kPlayerCapsuleRadiusMeters;
// Vertical climb/descent cap inside the terrain elevation envelope (descent is strictly clamped by localFloorY).
constexpr float kTerrainEnvelopeVerticalStepCapMeters = 350.0f;
// Above the planetary terrain envelope (inside <= 40 km local surface domain band), cap per-frame step to
// 48 D3 cells (3,072 m = 18.75% of D3 half-extent 16,384 m) so live reanchors retain > 81% D3 overlap (#120).
constexpr float kHighAltitudeLocalDomainStepCapMeters =
    48.0f * gpu::gpuSurfaceDomainSpacingMeters[3U];
// Above local surface domains (> 40 km orbital space), cap per-frame step to maxFlyAltitude / 120 (250,000 m,
// crossing 30,000 km in 2 s @ 60 Hz and < 2.3 deg Earth central angle per frame for exact anchor parallel transport).
constexpr float kOrbitalFlightStepCapMeters =
    static_cast<float>(gpu::gpuSurfaceMaxFlyAltitudeMeters / 120.0);

struct CapsuleHeightSample {
    bool hasSample = false;
    bool isFullyCovered = false;
    float maxHeightMeters = -1.0e9f;
    float maxCliffPenetrationMeters = 0.0f;
    float liquidSurfaceHeightMeters = -1.0e9f;
    float liquidDepthMeters = 0.0f;
    float contactedLiquidSurfaceHeightMeters = -std::numeric_limits<float>::infinity();
};

constexpr float kNoLiquidContactQuery = std::numeric_limits<float>::infinity();

void includeLiquidColumn(
    CapsuleHeightSample& sample, float surfaceHeightMeters, float depthMeters,
    float feetElevationMeters = kNoLiquidContactQuery
) noexcept {
    if (!(depthMeters > kLiquidSurfaceSeparationThresholdMeters)) return;
    if (surfaceHeightMeters > sample.liquidSurfaceHeightMeters ||
        (surfaceHeightMeters == sample.liquidSurfaceHeightMeters && depthMeters > sample.liquidDepthMeters)) {
        sample.liquidSurfaceHeightMeters = surfaceHeightMeters;
        sample.liquidDepthMeters = depthMeters;
    }
    // Test the vertical span before taking a maximum so an elevated pool cannot hide lower water.
    if (feetElevationMeters <= surfaceHeightMeters &&
        feetElevationMeters + kAvatarCollisionHeightMeters >= surfaceHeightMeters - depthMeters) {
        sample.contactedLiquidSurfaceHeightMeters =
            std::max(sample.contactedLiquidSurfaceHeightMeters, surfaceHeightMeters);
    }
}

void mergeLiquidSamples(CapsuleHeightSample& destination, const CapsuleHeightSample& source) noexcept {
    includeLiquidColumn(destination, source.liquidSurfaceHeightMeters, source.liquidDepthMeters);
    destination.contactedLiquidSurfaceHeightMeters =
        std::max(destination.contactedLiquidSurfaceHeightMeters, source.contactedLiquidSurfaceHeightMeters);
}

float computeWaveRiseLatencyLeadMeters(const gpu::GpuSurfaceProbeResult& probe) noexcept {
    if (!std::isfinite(probe.footSurfaceRateMetersPerSecond) ||
        probe.footSurfaceRateMetersPerSecond <= 0.0f) {
        return 0.0f;
    }
    return std::clamp(
        probe.footSurfaceRateMetersPerSecond * kProbeReadbackLatencySeconds,
        0.0f,
        kMaximumWaveRiseLeadMeters
    );
}

float resolveFootFluidDensityKilogramsPerCubicMeter(const gpu::GpuSurfaceProbeResult& probe) noexcept {
    const long clampedMaterialSlot = std::clamp(std::lround(probe.footGpuMaterialIndex), 0L, 127L);
    const auto footMaterialIdentifier = simulation::material::decodeGpuMaterialTableIndex(
        static_cast<std::uint32_t>(clampedMaterialSlot)
    );
    const double footTemperatureKelvin =
        (std::isfinite(probe.footTemperatureKelvin) && probe.footTemperatureKelvin > 1.0f)
            ? static_cast<double>(probe.footTemperatureKelvin)
            : ((std::isfinite(probe.temperatureKelvin) && probe.temperatureKelvin > 1.0f)
                   ? static_cast<double>(probe.temperatureKelvin)
                   : 293.15);
    const double densityKilogramsPerCubicMeter =
        simulation::material::computeMaterialDensityKilogramsPerCubicMeter(
            footMaterialIdentifier,
            footTemperatureKelvin
        );
    return std::clamp(
        static_cast<float>(densityKilogramsPerCubicMeter),
        kMinimumFluidDensityKilogramsPerCubicMeter,
        kMaximumFluidDensityKilogramsPerCubicMeter
    );
}

float reprojectYawAfterAnchorTransport(
    float yawRadians,
    const simulation::math::Vector3Double& previousEast,
    const simulation::math::Vector3Double& previousNorth,
    const simulation::math::Vector3Double& nextEast,
    const simulation::math::Vector3Double& nextNorth
) noexcept {
    const double sinYaw = std::sin(static_cast<double>(yawRadians));
    const double cosYaw = std::cos(static_cast<double>(yawRadians));
    const auto worldForward = simulation::math::addVectors(
        simulation::math::scaleVector(previousEast, sinYaw),
        simulation::math::scaleVector(previousNorth, cosYaw)
    );
    const double nextE = simulation::math::computeDotProduct(worldForward, nextEast);
    const double nextN = simulation::math::computeDotProduct(worldForward, nextNorth);
    if (std::hypot(nextE, nextN) < 1.0e-5) {
        return yawRadians;
    }
    return static_cast<float>(std::atan2(nextE, nextN));
}

float resolveLocalGroundHeightMeters(const world::SimulationWorldState& worldState) noexcept {
    const auto& probe = worldState.latestSurfaceProbeResult;
    const float probeFootH = probe.playerFootSurfaceHeightMeters;
    if (std::isfinite(probeFootH)) {
        return probeFootH;
    }
    const auto sample = simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    return static_cast<float>(sample.surfaceElevationOffsetMeters);
}

// Exact circular capsule vs voxel-column AABB overlap test over a single 32x32 GPU height patch.
// Compile-time specialization eliminates sqrt and cliff penetration work on free-surface queries (#127 Pass 2).
template <bool ComputeCliffPenetration>
CapsuleHeightSample sampleSingleHeightPatchGrid(
    const std::array<float, gpu::kGpuSurfaceProbePatchCellCount>& grid,
    const std::array<float, gpu::kGpuSurfaceProbePatchCellCount>& solidOrLiquidGrid,
    bool gridContainsCoarseLiquidDepth,
    float spacingMeters,
    float patchCenterEastMeters,
    float patchCenterNorthMeters,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float blockingThresholdY,
    float feetElevationMeters
) noexcept {
    CapsuleHeightSample out{};
    constexpr int kDim = static_cast<int>(gpu::kGpuSurfaceProbePatchDimension);
    const float halfSpan = 0.5f * static_cast<float>(kDim) * spacingMeters;

    const float relE = centerEastMeters - patchCenterEastMeters;
    const float relN = centerNorthMeters - patchCenterNorthMeters;
    if (std::abs(relE) > halfSpan + capsuleRadiusMeters ||
        std::abs(relN) > halfSpan + capsuleRadiusMeters) {
        return out;
    }
    out.isFullyCovered =
        (std::abs(relE) + capsuleRadiusMeters <= halfSpan) &&
        (std::abs(relN) + capsuleRadiusMeters <= halfSpan);

    const int peMin = std::clamp(static_cast<int>(std::floor((relE - capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const int peMax = std::clamp(static_cast<int>(std::floor((relE + capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const int pnMin = std::clamp(static_cast<int>(std::floor((relN - capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const int pnMax = std::clamp(static_cast<int>(std::floor((relN + capsuleRadiusMeters + halfSpan) / spacingMeters)), 0, kDim - 1);
    const float radiusSq = capsuleRadiusMeters * capsuleRadiusMeters;

    for (int pn = pnMin; pn <= pnMax; ++pn) {
        const float minN = static_cast<float>(pn) * spacingMeters - halfSpan;
        const float maxN = minN + spacingMeters;
        const float dN = std::max({minN - relN, relN - maxN, 0.0f});
        const float dNSq = dN * dN;
        if (dNSq >= radiusSq) {
            continue;
        }
        const std::size_t rowBase = static_cast<std::size_t>(pn) * static_cast<std::size_t>(kDim);
        for (int pe = peMin; pe <= peMax; ++pe) {
            const float minE = static_cast<float>(pe) * spacingMeters - halfSpan;
            const float maxE = minE + spacingMeters;
            const float dE = std::max({minE - relE, relE - maxE, 0.0f});
            const float distSq = dE * dE + dNSq;
            if (distSq < radiusSq) {
                const std::size_t cellIndex = rowBase + static_cast<std::size_t>(pe);
                const float cellH = grid[cellIndex];
                if (!std::isfinite(cellH)) {
                    continue;
                }
                out.hasSample = true;
                out.maxHeightMeters = std::max(out.maxHeightMeters, cellH);
                if constexpr (ComputeCliffPenetration) {
                    if (cellH > blockingThresholdY) {
                        const float pen = capsuleRadiusMeters - std::sqrt(distSq);
                        out.maxCliffPenetrationMeters = std::max(out.maxCliffPenetrationMeters, pen);
                    }
                } else {
                    const float reference = solidOrLiquidGrid[cellIndex];
                    if (std::isfinite(reference)) {
                        const float depthMeters = gridContainsCoarseLiquidDepth ? reference : cellH - reference;
                        includeLiquidColumn(out, cellH, depthMeters, feetElevationMeters);
                    }
                }
            }
        }
    }
    return out;
}

glm::vec2 computeFineCollisionPatchCenterMeters(const gpu::GpuSurfaceProbeResult& probe) noexcept {
    const glm::vec2 probeCenterMeters{probe.patchCenterEastMeters, probe.patchCenterNorthMeters};
    const auto* liquidPatch = probe.liquidContactPatch.get();
    if (liquidPatch == nullptr || liquidPatch->validFlag < 0.5f) {
        return probeCenterMeters;
    }

    // The fine patch occupies the middle of the liquid patch and inherits its anchor-relative phase.
    static_assert(gpu::kGpuSurfaceProbePatchSpacingMeters == gpu::gpuSurfaceDomainSpacingMeters[0U]);
    constexpr float liquidPatchHalfSpanMeters =
        0.5f * static_cast<float>(gpu::kGpuSurfaceProbeLiquidPatchDimension) * gpu::kGpuSurfaceProbePatchSpacingMeters;
    return probeCenterMeters + glm::vec2{
        liquidPatch->minimumRelativeEastMeters + liquidPatchHalfSpanMeters,
        liquidPatch->minimumRelativeNorthMeters + liquidPatchHalfSpanMeters,
    };
}

// Multi-scale GPU patch lookup: fine (+/-2.0 m, 0.125 m) when fully covered, else coarse (+/-16.0 m, 1.0 m max-pooled).
template <bool ComputeCliffPenetration>
CapsuleHeightSample sampleMultiScaleCapsulePatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float blockingThresholdY,
    float feetElevationMeters = kNoLiquidContactQuery
) noexcept {
    if (probe.patchValidFlag < 0.5f) {
        return CapsuleHeightSample{};
    }
    const glm::vec2 finePatchCenterMeters = computeFineCollisionPatchCenterMeters(probe);
    const CapsuleHeightSample fine = sampleSingleHeightPatchGrid<ComputeCliffPenetration>(
        ComputeCliffPenetration ? probe.localSolidHeightPatch : probe.localSurfaceHeightPatch,
        probe.localSolidHeightPatch,
        false,
        gpu::kGpuSurfaceProbePatchSpacingMeters,
        finePatchCenterMeters.x,
        finePatchCenterMeters.y,
        centerEastMeters,
        centerNorthMeters,
        capsuleRadiusMeters,
        blockingThresholdY,
        feetElevationMeters
    );
    if (fine.isFullyCovered) {
        return fine;
    }
    CapsuleHeightSample coarse = sampleSingleHeightPatchGrid<ComputeCliffPenetration>(
        ComputeCliffPenetration ? probe.coarseSolidHeightPatch : probe.coarseSurfaceHeightPatch,
        probe.coarseLiquidDepthPatch,
        true,
        gpu::kGpuSurfaceProbeCoarsePatchSpacingMeters,
        probe.patchCenterEastMeters,
        probe.patchCenterNorthMeters,
        centerEastMeters,
        centerNorthMeters,
        capsuleRadiusMeters,
        blockingThresholdY,
        feetElevationMeters
    );
    if (fine.hasSample) {
        coarse.hasSample = true;
        coarse.maxHeightMeters = std::max(coarse.maxHeightMeters, fine.maxHeightMeters);
        if constexpr (ComputeCliffPenetration) {
            coarse.maxCliffPenetrationMeters = std::max(coarse.maxCliffPenetrationMeters, fine.maxCliffPenetrationMeters);
        } else {
            mergeLiquidSamples(coarse, fine);
        }
    }
    return coarse;
}

CapsuleHeightSample sampleCapsuleSolidPatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float blockingThresholdY
) noexcept {
    return sampleMultiScaleCapsulePatch<true>(
        probe,
        centerEastMeters,
        centerNorthMeters,
        capsuleRadiusMeters,
        blockingThresholdY
    );
}

CapsuleHeightSample sampleCapsuleSurfacePatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    float feetElevationMeters = kNoLiquidContactQuery
) noexcept {
    return sampleMultiScaleCapsulePatch<false>(
        probe, centerEastMeters, centerNorthMeters, capsuleRadiusMeters, 1.0e9f, feetElevationMeters
    );
}

void refineCapsuleLiquidContact(
    const gpu::GpuSurfaceProbeResult& probe,
    float centerEastMeters,
    float centerNorthMeters,
    float capsuleRadiusMeters,
    CapsuleHeightSample& surface,
    float feetElevationMeters = kNoLiquidContactQuery
) noexcept {
    const auto* liquidPatch = probe.liquidContactPatch.get();
    if (liquidPatch == nullptr || liquidPatch->validFlag < 0.5f) {
        return;
    }

    constexpr int dimension = static_cast<int>(gpu::kGpuSurfaceProbeLiquidPatchDimension);
    constexpr float spacingMeters = gpu::kGpuSurfaceProbePatchSpacingMeters;
    constexpr float patchSpanMeters = static_cast<float>(dimension) * spacingMeters;
    const float relativeEastMeters = centerEastMeters - probe.patchCenterEastMeters - liquidPatch->minimumRelativeEastMeters;
    const float relativeNorthMeters = centerNorthMeters - probe.patchCenterNorthMeters - liquidPatch->minimumRelativeNorthMeters;
    if (relativeEastMeters < -capsuleRadiusMeters || relativeEastMeters > patchSpanMeters + capsuleRadiusMeters ||
        relativeNorthMeters < -capsuleRadiusMeters || relativeNorthMeters > patchSpanMeters + capsuleRadiusMeters) {
        return;
    }

    bool liquidPatchCoversCapsule = relativeEastMeters >= capsuleRadiusMeters &&
        relativeNorthMeters >= capsuleRadiusMeters && relativeEastMeters + capsuleRadiusMeters <= patchSpanMeters &&
        relativeNorthMeters + capsuleRadiusMeters <= patchSpanMeters;
    const auto columnAt = [](float coordinateMeters) {
        return std::clamp(static_cast<int>(std::floor(coordinateMeters / spacingMeters)), 0, dimension - 1);
    };
    const int firstEastColumn = columnAt(relativeEastMeters - capsuleRadiusMeters);
    const int lastEastColumn = columnAt(relativeEastMeters + capsuleRadiusMeters);
    const int firstNorthColumn = columnAt(relativeNorthMeters - capsuleRadiusMeters);
    const int lastNorthColumn = columnAt(relativeNorthMeters + capsuleRadiusMeters);
    const float radiusSquaredMeters = capsuleRadiusMeters * capsuleRadiusMeters;
    CapsuleHeightSample liquid{};
    for (int northColumn = firstNorthColumn; northColumn <= lastNorthColumn; ++northColumn) {
        const float minimumNorthMeters = static_cast<float>(northColumn) * spacingMeters;
        const float distanceNorthMeters = std::max({minimumNorthMeters - relativeNorthMeters,
            relativeNorthMeters - (minimumNorthMeters + spacingMeters), 0.0f});
        for (int eastColumn = firstEastColumn; eastColumn <= lastEastColumn; ++eastColumn) {
            const float minimumEastMeters = static_cast<float>(eastColumn) * spacingMeters;
            const float distanceEastMeters = std::max({minimumEastMeters - relativeEastMeters,
                relativeEastMeters - (minimumEastMeters + spacingMeters), 0.0f});
            if (distanceEastMeters * distanceEastMeters + distanceNorthMeters * distanceNorthMeters >= radiusSquaredMeters) {
                continue;
            }
            const auto& column = liquidPatch->columns[static_cast<std::size_t>(northColumn * dimension + eastColumn)];
            if (column.liquidDepthMeters < 0.0f || !std::isfinite(column.liquidDepthMeters) ||
                !std::isfinite(column.surfaceHeightMeters)) {
                liquidPatchCoversCapsule = false;
                continue;
            }
            includeLiquidColumn(liquid, column.surfaceHeightMeters, column.liquidDepthMeters, feetElevationMeters);
        }
    }
    if (liquidPatchCoversCapsule) {
        surface.liquidSurfaceHeightMeters = liquid.liquidSurfaceHeightMeters;
        surface.liquidDepthMeters = liquid.liquidDepthMeters;
        surface.contactedLiquidSurfaceHeightMeters = liquid.contactedLiquidSurfaceHeightMeters;
    } else {
        mergeLiquidSamples(surface, liquid);
    }
}

// Single-pass exact swept-capsule free-surface height query over a horizontal segment A -> B (#127 P2).
// Distinguishes liquid wave crests (surfaceHeight > solidHeight + 0.05 m) from solid cliffs so narrow
// liquid crests (< 1 frame step wide, down to a single 0.125 m D0 voxel) lift Fly/Walk cleanly while
// solid cliffs remain governed strictly by horizontal capsule wall-blocking.
CapsuleHeightSample sampleSingleSweptWavePatchGrid(
    const std::array<float, gpu::kGpuSurfaceProbePatchCellCount>& surfaceGrid,
    const std::array<float, gpu::kGpuSurfaceProbePatchCellCount>& solidGrid,
    float spacingMeters,
    float patchCenterEastMeters,
    float patchCenterNorthMeters,
    float startEastMeters,
    float startNorthMeters,
    float endEastMeters,
    float endNorthMeters,
    float capsuleRadiusMeters,
    float solidClimbableThresholdY
) noexcept {
    CapsuleHeightSample out{};
    constexpr int kPatchDimension = static_cast<int>(gpu::kGpuSurfaceProbePatchDimension);
    const float halfSpan = 0.5f * static_cast<float>(kPatchDimension) * spacingMeters;

    const float startRelativeEast = startEastMeters - patchCenterEastMeters;
    const float startRelativeNorth = startNorthMeters - patchCenterNorthMeters;
    const float endRelativeEast = endEastMeters - patchCenterEastMeters;
    const float endRelativeNorth = endNorthMeters - patchCenterNorthMeters;

    const float minimumSegmentEast = std::min(startRelativeEast, endRelativeEast);
    const float maximumSegmentEast = std::max(startRelativeEast, endRelativeEast);
    const float minimumSegmentNorth = std::min(startRelativeNorth, endRelativeNorth);
    const float maximumSegmentNorth = std::max(startRelativeNorth, endRelativeNorth);

    if (maximumSegmentEast + capsuleRadiusMeters < -halfSpan ||
        minimumSegmentEast - capsuleRadiusMeters > halfSpan ||
        maximumSegmentNorth + capsuleRadiusMeters < -halfSpan ||
        minimumSegmentNorth - capsuleRadiusMeters > halfSpan) {
        return out;
    }

    out.isFullyCovered =
        (minimumSegmentEast - capsuleRadiusMeters >= -halfSpan) &&
        (maximumSegmentEast + capsuleRadiusMeters <= halfSpan) &&
        (minimumSegmentNorth - capsuleRadiusMeters >= -halfSpan) &&
        (maximumSegmentNorth + capsuleRadiusMeters <= halfSpan);

    const int eastBegin = std::clamp(
        static_cast<int>(std::floor((minimumSegmentEast - capsuleRadiusMeters + halfSpan) / spacingMeters)),
        0,
        kPatchDimension - 1
    );
    const int eastEnd = std::clamp(
        static_cast<int>(std::floor((maximumSegmentEast + capsuleRadiusMeters + halfSpan) / spacingMeters)),
        0,
        kPatchDimension - 1
    );
    const int northBegin = std::clamp(
        static_cast<int>(std::floor((minimumSegmentNorth - capsuleRadiusMeters + halfSpan) / spacingMeters)),
        0,
        kPatchDimension - 1
    );
    const int northEnd = std::clamp(
        static_cast<int>(std::floor((maximumSegmentNorth + capsuleRadiusMeters + halfSpan) / spacingMeters)),
        0,
        kPatchDimension - 1
    );

    const float segmentDeltaEast = endRelativeEast - startRelativeEast;
    const float segmentDeltaNorth = endRelativeNorth - startRelativeNorth;
    const float segmentLengthSquared =
        segmentDeltaEast * segmentDeltaEast + segmentDeltaNorth * segmentDeltaNorth;
    const float reciprocalSegmentLengthSquared =
        (segmentLengthSquared > 1.0e-10f) ? (1.0f / segmentLengthSquared) : 0.0f;
    const float radiusSquared = capsuleRadiusMeters * capsuleRadiusMeters;

    for (int northCell = northBegin; northCell <= northEnd; ++northCell) {
        const float cellMinimumNorth = static_cast<float>(northCell) * spacingMeters - halfSpan;
        const float cellMaximumNorth = cellMinimumNorth + spacingMeters;
        const float cellCenterNorth = cellMinimumNorth + 0.5f * spacingMeters;
        const std::size_t rowBase = static_cast<std::size_t>(northCell) * static_cast<std::size_t>(kPatchDimension);
        for (int eastCell = eastBegin; eastCell <= eastEnd; ++eastCell) {
            const float cellMinimumEast = static_cast<float>(eastCell) * spacingMeters - halfSpan;
            const float cellMaximumEast = cellMinimumEast + spacingMeters;
            const float cellCenterEast = cellMinimumEast + 0.5f * spacingMeters;

            const float projectionFraction = (segmentLengthSquared > 1.0e-10f)
                ? std::clamp(
                      ((cellCenterEast - startRelativeEast) * segmentDeltaEast +
                       (cellCenterNorth - startRelativeNorth) * segmentDeltaNorth) *
                          reciprocalSegmentLengthSquared,
                      0.0f,
                      1.0f
                  )
                : 0.0f;
            const float closestEast = startRelativeEast + segmentDeltaEast * projectionFraction;
            const float closestNorth = startRelativeNorth + segmentDeltaNorth * projectionFraction;
            const float deltaEast = std::max({cellMinimumEast - closestEast, closestEast - cellMaximumEast, 0.0f});
            const float deltaNorth = std::max({cellMinimumNorth - closestNorth, closestNorth - cellMaximumNorth, 0.0f});
            if ((deltaEast * deltaEast + deltaNorth * deltaNorth) >= radiusSquared) {
                continue;
            }

            const std::size_t cellIndex = rowBase + static_cast<std::size_t>(eastCell);
            const float cellSurfaceHeight = surfaceGrid[cellIndex];
            if (!std::isfinite(cellSurfaceHeight)) {
                continue;
            }
            const float cellSolidHeight = solidGrid[cellIndex];
            const bool isLiquidWaveCell =
                std::isfinite(cellSolidHeight) &&
                (cellSurfaceHeight > cellSolidHeight + kLiquidSurfaceSeparationThresholdMeters);
            if (isLiquidWaveCell || cellSurfaceHeight <= solidClimbableThresholdY) {
                out.hasSample = true;
                out.maxHeightMeters = std::max(out.maxHeightMeters, cellSurfaceHeight);
            }
        }
    }
    return out;
}

CapsuleHeightSample sampleSweptCapsuleWaveHeightPatch(
    const gpu::GpuSurfaceProbeResult& probe,
    float startEastMeters,
    float startNorthMeters,
    float endEastMeters,
    float endNorthMeters,
    float capsuleRadiusMeters,
    float solidClimbableThresholdY
) noexcept {
    if (probe.patchValidFlag < 0.5f) {
        return CapsuleHeightSample{};
    }
    const glm::vec2 finePatchCenterMeters = computeFineCollisionPatchCenterMeters(probe);
    const CapsuleHeightSample fine = sampleSingleSweptWavePatchGrid(
        probe.localSurfaceHeightPatch,
        probe.localSolidHeightPatch,
        gpu::kGpuSurfaceProbePatchSpacingMeters,
        finePatchCenterMeters.x,
        finePatchCenterMeters.y,
        startEastMeters,
        startNorthMeters,
        endEastMeters,
        endNorthMeters,
        capsuleRadiusMeters,
        solidClimbableThresholdY
    );
    if (fine.isFullyCovered) {
        return fine;
    }
    CapsuleHeightSample coarse = sampleSingleSweptWavePatchGrid(
        probe.coarseSurfaceHeightPatch,
        probe.coarseSolidHeightPatch,
        gpu::kGpuSurfaceProbeCoarsePatchSpacingMeters,
        probe.patchCenterEastMeters,
        probe.patchCenterNorthMeters,
        startEastMeters,
        startNorthMeters,
        endEastMeters,
        endNorthMeters,
        capsuleRadiusMeters,
        solidClimbableThresholdY
    );
    if (fine.hasSample) {
        coarse.hasSample = true;
        coarse.maxHeightMeters = std::max(coarse.maxHeightMeters, fine.maxHeightMeters);
    }
    return coarse;
}

bool isCandidateBlockedByCliff(
    const gpu::GpuSurfaceProbeResult& probe,
    float currentEast,
    float currentNorth,
    float candidateEast,
    float candidateNorth,
    float capsuleRadiusMeters,
    float blockingThresholdY,
    bool requireVerifiedCoverage
) noexcept {
    const CapsuleHeightSample cand =
        sampleCapsuleSolidPatch(probe, candidateEast, candidateNorth, capsuleRadiusMeters, blockingThresholdY);
    if (requireVerifiedCoverage && !cand.isFullyCovered) {
        // Never allow moving blindly beyond verified collision patch coverage (#110 follow-up Finding 1).
        // Permit only moving strictly back toward the patch center if starting outside coverage.
        const float curDist = std::hypot(currentEast - probe.patchCenterEastMeters, currentNorth - probe.patchCenterNorthMeters);
        const float candDist = std::hypot(candidateEast - probe.patchCenterEastMeters, candidateNorth - probe.patchCenterNorthMeters);
        if (candDist >= curDist - 1.0e-4f) {
            return true;
        }
    }
    if (!cand.hasSample || cand.maxCliffPenetrationMeters <= 0.0f) {
        return false;
    }
    const CapsuleHeightSample cur =
        sampleCapsuleSolidPatch(probe, currentEast, currentNorth, capsuleRadiusMeters, blockingThresholdY);
    // Allow moving strictly away from a cliff if already slightly overlapping its perimeter halo.
    if (cur.hasSample && cur.maxCliffPenetrationMeters > 0.0f &&
        cand.maxCliffPenetrationMeters < cur.maxCliffPenetrationMeters - 1.0e-4f) {
        return false;
    }
    return true;
}

// Sub-stepped swept circular capsule horizontal move with smooth axis wall-sliding (#110).
void sweepCapsuleHorizontal(
    const gpu::GpuSurfaceProbeResult& probe,
    float startEast,
    float startNorth,
    float& inOutDeltaEast,
    float& inOutDeltaNorth,
    float blockingThresholdY,
    bool requireVerifiedCoverage,
    CapsuleHeightSample& outFinalSample
) noexcept {
    if (probe.patchValidFlag < 0.5f) {
        // Fallback for synthetic CPU tests without a GPU 32x32 patch.
        if (inOutDeltaEast > 0.0f && probe.footEastSurfaceHeightMeters > blockingThresholdY) {
            inOutDeltaEast = 0.0f;
        } else if (inOutDeltaEast < 0.0f && probe.footWestSurfaceHeightMeters > blockingThresholdY) {
            inOutDeltaEast = 0.0f;
        }
        if (inOutDeltaNorth > 0.0f && probe.footNorthSurfaceHeightMeters > blockingThresholdY) {
            inOutDeltaNorth = 0.0f;
        } else if (inOutDeltaNorth < 0.0f && probe.footSouthSurfaceHeightMeters > blockingThresholdY) {
            inOutDeltaNorth = 0.0f;
        }
        outFinalSample = CapsuleHeightSample{};
        return;
    }

    const float totalDist = std::hypot(inOutDeltaEast, inOutDeltaNorth);
    const int substeps = (totalDist > 1.0e-5f)
        ? std::clamp(static_cast<int>(std::ceil(totalDist / kSweepMaxSubstepMeters)), 1, 256)
        : 1;
    const float stepE = inOutDeltaEast / static_cast<float>(substeps);
    const float stepN = inOutDeltaNorth / static_cast<float>(substeps);

    float curE = startEast;
    float curN = startNorth;
    for (int s = 0; s < substeps; ++s) {
        if (totalDist <= 1.0e-5f) {
            break;
        }
        const float tryE = curE + stepE;
        const float tryN = curN + stepN;
        if (!isCandidateBlockedByCliff(probe, curE, curN, tryE, tryN, kPlayerCapsuleRadiusMeters, blockingThresholdY, requireVerifiedCoverage)) {
            curE = tryE;
            curN = tryN;
            continue;
        }
        bool slid = false;
        if (std::abs(stepE) > 1.0e-6f &&
            !isCandidateBlockedByCliff(probe, curE, curN, tryE, curN, kPlayerCapsuleRadiusMeters, blockingThresholdY, requireVerifiedCoverage)) {
            curE = tryE;
            slid = true;
        }
        if (std::abs(stepN) > 1.0e-6f &&
            !isCandidateBlockedByCliff(probe, curE, curN, curE, tryN, kPlayerCapsuleRadiusMeters, blockingThresholdY, requireVerifiedCoverage)) {
            curN = tryN;
            slid = true;
        }
        if (!slid) {
            break;
        }
    }

    inOutDeltaEast = curE - startEast;
    inOutDeltaNorth = curN - startNorth;
    outFinalSample = sampleCapsuleSolidPatch(probe, curE, curN, kPlayerCapsuleRadiusMeters, blockingThresholdY);
}

} // namespace

bool hasPlayerSupportAtLandingHeight(const gpu::GpuSurfaceProbeResult& probe) noexcept {
    const float landingFeetHeightMeters = probe.playerFootSurfaceHeightMeters;
    const float centerSolidHeightMeters =
        probe.footCenterSurfaceHeightMeters - probe.footMobileFluidDepthMeters;
    if (std::abs(landingFeetHeightMeters - centerSolidHeightMeters) <= kLiquidSurfaceSeparationThresholdMeters) {
        return true;
    }

    const CapsuleHeightSample solidSupport = sampleCapsuleSolidPatch(
        probe,
        probe.patchCenterEastMeters,
        probe.patchCenterNorthMeters,
        kPlayerCapsuleRadiusMeters,
        landingFeetHeightMeters + kLiquidSurfaceSeparationThresholdMeters
    );
    return solidSupport.hasSample && solidSupport.isFullyCovered &&
        std::abs(landingFeetHeightMeters - solidSupport.maxHeightMeters) <= kLiquidSurfaceSeparationThresholdMeters;
}

float computeSafeUnprobedFlightFeetElevationMeters(
    const world::SimulationWorldState& worldState,
    float localGroundElevationMeters
) noexcept {
    const world::SurfaceReliefEnvelope envelope = world::computePlanetarySurfaceReliefEnvelope(worldState);
    const float maxTerrainElevationMeters = std::max(
        static_cast<float>(envelope.maxSurfaceElevationMeters),
        localGroundElevationMeters
    );
    return maxTerrainElevationMeters + kFlyFloorClearanceMeters + kFlyCliffThresholdAboveFeetMeters;
}

void stepPlayerLocomotion(
    world::SimulationWorldState& worldState,
    const PlayerLocomotionCommand& command,
    double frameDeltaSeconds
) {
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels) {
        return;
    }
    const bool awaitingSurfaceResetProbe =
        worldState.requiresGpuSurfaceReset &&
        worldState.latestSurfaceProbeResult.probeAnchorGeneration != 0ULL &&
        worldState.latestSurfaceProbeResult.probeAnchorGeneration != worldState.surfaceAnchorGeneration;
    if (awaitingSurfaceResetProbe) {
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = false;
        return;
    }

    const float dt = static_cast<float>(std::clamp(frameDeltaSeconds, 0.0005, 0.05));
    auto& cam = worldState.cameraState;
    auto& loco = worldState.playerLocomotion;
    const auto& probe = worldState.latestSurfaceProbeResult;

    // Smooth telescope zoom (Z hold: 16 deg vs 62 deg default).
    const float targetFov = command.zoomHeld ? kPlayerZoomFovRadians : kPlayerDefaultFovRadians;
    const float fovBlend = std::min(1.0f, dt * 14.0f);
    loco.currentFieldOfViewRadians += (targetFov - loco.currentFieldOfViewRadians) * fovBlend;
    cam.verticalFieldOfViewRadians = loco.currentFieldOfViewRadians;

    const glm::vec3 lookDir = camera::computeSurfaceForwardDirection(cam);
    const glm::vec3 flatLook = glm::normalize(glm::vec3{lookDir.x, 0.0f, lookDir.z});
    const glm::vec3 rightDir = glm::normalize(glm::cross(flatLook, glm::vec3{0.0f, 1.0f, 0.0f}));

    const float eyeHeight = cam.eyeHeightAboveSurfaceMeters;
    const float groundY = resolveLocalGroundHeightMeters(worldState);
    const float startEast = cam.surfacePositionMeters.x;
    const float startNorth = -cam.surfacePositionMeters.z;
    float feetY = cam.surfacePositionMeters.y - eyeHeight;

    const auto previousEastAxis = worldState.surfaceAnchor.eastAxis;
    const auto previousNorthAxis = worldState.surfaceAnchor.northAxis;

    const float waveRiseLeadMeters = computeWaveRiseLatencyLeadMeters(probe);

    if (!cam.isWalkModeEnabled) {
        const float predictedFootSurfaceHeightMeters = std::isfinite(probe.playerFootSurfaceHeightMeters)
            ? probe.playerFootSurfaceHeightMeters + waveRiseLeadMeters
            : groundY;
        // Original DeRivean 3D flight with swept solid-cliff collision & swept wave-crest clearance (#110, #127).
        loco.verticalVelocityMetersPerSecond = 0.0f;
        loco.isGrounded = false;
        loco.isIntentionallySubmerged = false;

        glm::vec3 thrust{0.0f, command.ascendInput, 0.0f};
        thrust += lookDir * command.forwardInput;
        thrust += rightDir * command.rightInput;
        const float thrustLen = glm::length(thrust);

        const float altitudeAboveGround = std::max(0.0f, feetY - groundY);
        const float safeUnprobedFeetY = computeSafeUnprobedFlightFeetElevationMeters(worldState, groundY);
        const float orbitalFlightFeetY = std::max(
            safeUnprobedFeetY,
            static_cast<float>(gpu::gpuSurfaceLocalDomainsMaxAltitudeMeters)
        );
        const bool startsAboveTerrainEnvelope = (feetY > safeUnprobedFeetY);

        const float cruiseBase = std::max(kPlayerFlySpeedMetersPerSecond, cam.surfaceMoveSpeedMetersPerSecond);
        float speed = cruiseBase;
        if (command.boostHeld) {
            const float altitudeScale = 1.0f + altitudeAboveGround / 1000.0f;
            speed = std::max(
                kPlayerBoostFlySpeedMetersPerSecond * std::min(altitudeScale, 60.0f),
                altitudeAboveGround * 0.90f
            );
        } else if (altitudeAboveGround > 250.0f) {
            speed = std::max(cruiseBase, altitudeAboveGround * 0.45f);
        }

        if (thrustLen > 1.0e-4f) {
            const glm::vec3 normalizedThrust = thrust / std::max(1.0f, thrustLen);
            float perFrameStepCap = kTerrainEnvelopeVerticalStepCapMeters;
            if (startsAboveTerrainEnvelope) {
                perFrameStepCap = (feetY > orbitalFlightFeetY)
                    ? kOrbitalFlightStepCapMeters
                    : kHighAltitudeLocalDomainStepCapMeters;
            } else if (altitudeAboveGround < kNearGroundFinePatchHeightMeters) {
                perFrameStepCap = kNearGroundFineStepCapMeters;
            }
            glm::vec3 displacement = normalizedThrust * std::min(speed * dt, perFrameStepCap);
            float deltaEast = displacement.x;
            float deltaNorth = -displacement.z;
            float deltaUp = displacement.y;

            // Leaving verified collision coverage is provably safe ONLY when the entire frame segment
            // [feetY, feetY + deltaUp] stays strictly above safeUnprobedFeetY (the maximum possible planetary
            // relief envelope + clearance; planetary curvature bends strictly downward from the anchor).
            // When diving from above into the terrain envelope, clamp arrival to safeUnprobedFeetY so the next
            // frame engages verified collision coverage before descending into potential mountain relief (#120).
            const bool requireVerifiedCoverage = !startsAboveTerrainEnvelope;
            if (startsAboveTerrainEnvelope && (feetY + deltaUp) < safeUnprobedFeetY) {
                const float diveFraction = std::clamp((feetY - safeUnprobedFeetY) / (-deltaUp), 0.0f, 1.0f);
                deltaEast *= diveFraction;
                deltaNorth *= diveFraction;
                deltaUp = safeUnprobedFeetY - feetY;
            }

            if (requireVerifiedCoverage) {
                const float horizontalCap = (altitudeAboveGround < kNearGroundFinePatchHeightMeters)
                    ? kNearGroundFineStepCapMeters
                    : kCoarsePatchVerifiedStepCapMeters;
                const float horizontalDist = std::hypot(deltaEast, deltaNorth);
                if (horizontalDist > horizontalCap) {
                    const float scale = horizontalCap / horizontalDist;
                    deltaEast *= scale;
                    deltaNorth *= scale;
                }
            }

            // Block horizontal cliff penetration inside the terrain elevation envelope via multi-scale swept
            // capsule test (fine +/-2 m + coarse +/-16 m max-pooled), testing against the lowest elevation
            // reached during the frame so steep dives cannot clip tall cliffs (#110, #120).
            const float lowestSegmentFeetY = std::min(
                feetY,
                std::max(feetY + deltaUp, groundY + kFlyFloorClearanceMeters)
            );
            const float flyCliffThresholdY =
                (requireVerifiedCoverage ? lowestSegmentFeetY : (feetY + std::max(0.0f, deltaUp))) +
                kFlyCliffThresholdAboveFeetMeters;
            CapsuleHeightSample finalSolid{};
            if (requireVerifiedCoverage) {
                sweepCapsuleHorizontal(
                    probe, startEast, startNorth, deltaEast, deltaNorth, flyCliffThresholdY, true, finalSolid
                );
            }

            const float destinationEast = startEast + deltaEast;
            const float destinationNorth = startNorth + deltaNorth;
            const CapsuleHeightSample sweptWaveSurface = sampleSweptCapsuleWaveHeightPatch(
                probe,
                startEast,
                startNorth,
                destinationEast,
                destinationNorth,
                kPlayerCapsuleRadiusMeters,
                flyCliffThresholdY
            );

            float localFloorY = predictedFootSurfaceHeightMeters;
            if (finalSolid.hasSample && finalSolid.maxHeightMeters <= flyCliffThresholdY) {
                localFloorY = std::max(localFloorY, finalSolid.maxHeightMeters);
            }
            if (sweptWaveSurface.hasSample) {
                localFloorY = std::max(localFloorY, sweptWaveSurface.maxHeightMeters);
            }
            const float minimumFlyFeetY = localFloorY + kFlyFloorClearanceMeters;
            if (feetY + deltaUp < minimumFlyFeetY) {
                deltaUp = minimumFlyFeetY - feetY;
            }

            world::moveSurfaceCameraAndReanchor(worldState, deltaEast, deltaNorth, deltaUp);
            cam.surfaceYawRadians = reprojectYawAfterAnchorTransport(
                cam.surfaceYawRadians,
                previousEastAxis,
                previousNorthAxis,
                worldState.surfaceAnchor.eastAxis,
                worldState.surfaceAnchor.northAxis
            );
        } else {
            const CapsuleHeightSample hoverSurface = sampleCapsuleSurfacePatch(
                probe, startEast, startNorth, kPlayerCapsuleRadiusMeters
            );
            float hoverFloorY = predictedFootSurfaceHeightMeters;
            if (hoverSurface.hasSample) {
                const float hoverCliffThresholdY = feetY + kFlyCliffThresholdAboveFeetMeters;
                bool useHoverSurfaceHeight = (hoverSurface.maxHeightMeters <= hoverCliffThresholdY);
                if (!useHoverSurfaceHeight) {
                    const CapsuleHeightSample hoverSolid = sampleCapsuleSolidPatch(
                        probe, startEast, startNorth, kPlayerCapsuleRadiusMeters, hoverCliffThresholdY
                    );
                    const float hoverSolidHeight = hoverSolid.hasSample ? hoverSolid.maxHeightMeters : -1.0e9f;
                    useHoverSurfaceHeight =
                        (hoverSurface.maxHeightMeters > hoverSolidHeight + kLiquidSurfaceSeparationThresholdMeters);
                }
                if (useHoverSurfaceHeight) {
                    hoverFloorY = std::max(hoverFloorY, hoverSurface.maxHeightMeters);
                }
            }
            if (feetY < hoverFloorY + kFlyFloorClearanceMeters) {
                cam.surfacePositionMeters.y = hoverFloorY + kFlyFloorClearanceMeters + eyeHeight;
            }
        }
        return;
    }

    // Walk & Swim Mode: authoritative gravity, continuous density-coupled Archimedes buoyancy + 3D swimming/diving
    // in mobile liquids, Space jumping, 0.28 m step-up & floor-stick, and swept 32x32 capsule collision (#110, #127).
    const float gravity = static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
    const CapsuleHeightSample startSolid = sampleCapsuleSolidPatch(
        probe, startEast, startNorth, kPlayerCapsuleRadiusMeters, feetY + kPlayerStepUpHeightMeters
    );
    CapsuleHeightSample startSurface = sampleCapsuleSurfacePatch(
        probe, startEast, startNorth, kPlayerCapsuleRadiusMeters, feetY
    );
    refineCapsuleLiquidContact(probe, startEast, startNorth, kPlayerCapsuleRadiusMeters, startSurface, feetY);
    const bool unpositionedProbeHasLiquid = probe.patchValidFlag < 0.5f && probe.footSolidFraction < 0.60f;
    float unpositionedLiquidDepthMeters = 0.0f;
    if (unpositionedProbeHasLiquid) {
        unpositionedLiquidDepthMeters = probe.footMobileFluidDepthMeters;
        if (unpositionedLiquidDepthMeters <= kLiquidSurfaceSeparationThresholdMeters) {
            unpositionedLiquidDepthMeters = probe.fluidDepthMeters > kLiquidSurfaceSeparationThresholdMeters
                ? probe.fluidDepthMeters : 4.0f;
        }
        CapsuleHeightSample unpositionedContact{};
        includeLiquidColumn(unpositionedContact, groundY, unpositionedLiquidDepthMeters, feetY);
        startSurface.contactedLiquidSurfaceHeightMeters = std::max(
            startSurface.contactedLiquidSurfaceHeightMeters, unpositionedContact.contactedLiquidSurfaceHeightMeters
        );
    }
    const float currentSurfaceY =
        (startSurface.hasSample && startSurface.isFullyCovered
             ? std::max(groundY, startSurface.maxHeightMeters)
             : groundY) +
        waveRiseLeadMeters;
    // Horizontal drag and current require contact with measured liquid. The predicted crest below
    // is used for vertical response and clearance while the next GPU probe is pending.
    const bool touchesLiquidAtStart = std::isfinite(startSurface.contactedLiquidSurfaceHeightMeters);
    const float startSubmergeDepthMeters = touchesLiquidAtStart
        ? startSurface.contactedLiquidSurfaceHeightMeters - feetY : 0.0f;
    const float liquidDrag = std::max(0.45f, 1.0f - 0.45f * std::min(startSubmergeDepthMeters, 1.4f));

    float moveSpeed = command.sprintHeld ? kPlayerSprintSpeedMetersPerSecond : kPlayerWalkSpeedMetersPerSecond;
    if (command.boostHeld) {
        moveSpeed *= kPlayerFootBoostMultiplier;
    }
    moveSpeed *= liquidDrag;

    glm::vec3 wishHorizontal = flatLook * command.forwardInput + rightDir * command.rightInput;
    const float wishLen = glm::length(wishHorizontal);
    if (wishLen > 1.0f) {
        wishHorizontal /= wishLen;
    }
    float velEast = wishHorizontal.x * moveSpeed;
    float velNorth = -wishHorizontal.z * moveSpeed;

    // Couple live GPU surface current drift when wading or swimming in mobile liquid.
    if (touchesLiquidAtStart) {
        velEast += std::clamp(probe.footFlowVelocityEastMetersPerSecond * 0.55f, -3.5f, 3.5f);
        velNorth += std::clamp(probe.footFlowVelocityNorthMetersPerSecond * 0.55f, -3.5f, 3.5f);
    }

    float deltaEast = velEast * dt;
    float deltaNorth = velNorth * dt;
    const float maxClimbableY = feetY + kPlayerStepUpHeightMeters;
    const bool hasHorizontalMovement =
        (std::abs(deltaEast) > 1.0e-6f || std::abs(deltaNorth) > 1.0e-6f);
    CapsuleHeightSample finalSolid = startSolid;
    if (hasHorizontalMovement) {
        sweepCapsuleHorizontal(probe, startEast, startNorth, deltaEast, deltaNorth, maxClimbableY, true, finalSolid);
    }

    const float destinationEast = startEast + deltaEast;
    const float destinationNorth = startNorth + deltaNorth;
    const bool movedHorizontally =
        (std::abs(deltaEast) > 1.0e-6f || std::abs(deltaNorth) > 1.0e-6f);
    CapsuleHeightSample finalSurface = startSurface;
    if (movedHorizontally) {
        finalSurface = sampleCapsuleSurfacePatch(probe, destinationEast, destinationNorth, kPlayerCapsuleRadiusMeters);
        refineCapsuleLiquidContact(probe, destinationEast, destinationNorth, kPlayerCapsuleRadiusMeters, finalSurface);
    }
    const CapsuleHeightSample sweptWalkWave = movedHorizontally
        ? sampleSweptCapsuleWaveHeightPatch(
              probe,
              startEast,
              startNorth,
              destinationEast,
              destinationNorth,
              kPlayerCapsuleRadiusMeters,
              maxClimbableY
          )
        : startSurface;
    // A positioned patch can confirm liquid at the destination. Its old foot sample cannot fill gaps in coverage.
    const bool footprintContainsLiquid = finalSurface.liquidDepthMeters > kLiquidSurfaceSeparationThresholdMeters;
    const float effectiveLiquidDepthMeters = footprintContainsLiquid
        ? finalSurface.liquidDepthMeters : unpositionedLiquidDepthMeters;
    const bool destinationHasMobileLiquid = footprintContainsLiquid || unpositionedProbeHasLiquid;
    const float rawDestinationSurfaceHeightMeters = finalSurface.hasSample
        ? (finalSurface.isFullyCovered ? finalSurface.maxHeightMeters : std::max(groundY, finalSurface.maxHeightMeters))
        : groundY;
    const float sweptSurfaceHeightMeters = sweptWalkWave.hasSample
        ? std::max(rawDestinationSurfaceHeightMeters, sweptWalkWave.maxHeightMeters)
        : rawDestinationSurfaceHeightMeters;
    const float predictedLiquidSurfaceHeightMeters = (footprintContainsLiquid
        ? finalSurface.liquidSurfaceHeightMeters
        : sweptSurfaceHeightMeters) + waveRiseLeadMeters;
    const float contactSurfaceHeightMeters = footprintContainsLiquid
        ? predictedLiquidSurfaceHeightMeters
        : std::max(currentSurfaceY, predictedLiquidSurfaceHeightMeters);
    const bool inLiquidColumn =
        destinationHasMobileLiquid && (effectiveLiquidDepthMeters > kLiquidSurfaceSeparationThresholdMeters) &&
        (feetY <= contactSurfaceHeightMeters + 0.08f);

    float newFeetY = feetY;
    if (inLiquidColumn) {
        // The measured liquid height and depth describe the same column at the same instant.
        // Predicting the rising free surface only affects liquid contact and the response to it.
        const float measuredLiquidSurfaceHeightMeters = footprintContainsLiquid
            ? finalSurface.liquidSurfaceHeightMeters
            : groundY;
        const float measuredBedHeightMeters = measuredLiquidSurfaceHeightMeters - effectiveLiquidDepthMeters;
        const float solidSupportHeightMeters = finalSolid.hasSample && finalSolid.maxHeightMeters <= maxClimbableY
            ? std::max(finalSolid.maxHeightMeters, measuredBedHeightMeters)
            : measuredBedHeightMeters;
        const float fluidDensityKilogramsPerCubicMeter = resolveFootFluidDensityKilogramsPerCubicMeter(probe);
        const float densityRatio =
            fluidDensityKilogramsPerCubicMeter / kAvatarReferenceDensityKilogramsPerCubicMeter;
        const float destinationSubmergeDepthMeters = std::max(0.0f, predictedLiquidSurfaceHeightMeters - feetY);
        const float submergedVolumeFraction =
            std::clamp(destinationSubmergeDepthMeters / kAvatarCollisionHeightMeters, 0.0f, 1.0f);
        const float buoyancyAccelerationRatio =
            std::clamp(densityRatio * submergedVolumeFraction, 0.0f, kMaximumBuoyancyAccelerationRatio);
        const float buoyancySpringStiffnessPerSecondSquared =
            gravity * densityRatio / kAvatarCollisionHeightMeters;
        const float verticalDampingPerSecond =
            std::max(3.5f, 1.45f * std::sqrt(std::max(buoyancySpringStiffnessPerSecondSquared, 0.0f)));
        const float waveVerticalVelocityMetersPerSecond =
            std::isfinite(probe.footSurfaceRateMetersPerSecond)
                ? std::clamp(probe.footSurfaceRateMetersPerSecond, -12.0f, 12.0f)
                : 0.0f;

        // Intentional submersion is entered strictly via explicit dive input (C / ascendInput < 0),
        // never by an incoming wave crest momentarily washing above the camera eye (#127 P2 review fix).
        if (command.ascendInput < -0.05f) {
            loco.isIntentionallySubmerged = true;
        }
        const float pitchSwim =
            (loco.isIntentionallySubmerged && command.forwardInput > 0.15f) ? (command.forwardInput * lookDir.y) : 0.0f;
        const float verticalInput = std::clamp(command.ascendInput + pitchSwim * 1.15f, -1.0f, 1.0f);
        const bool isIntentionallyDiving =
            (command.ascendInput < -0.05f) || (loco.isIntentionallySubmerged && verticalInput < -0.05f);

        if (command.jumpPressed && destinationSubmergeDepthMeters < 0.75f) {
            loco.verticalVelocityMetersPerSecond =
                std::max(kPlayerSwimStrokeSpeedMetersPerSecond, kPlayerJumpSpeedMetersPerSecond * 0.85f);
            loco.isIntentionallySubmerged = false;
        } else if (std::abs(verticalInput) > 0.05f) {
            const float targetSwimVelocity =
                verticalInput * (command.sprintHeld ? kSwimSprintVerticalSpeedMetersPerSecond : kSwimVerticalSpeedMetersPerSecond);
            loco.verticalVelocityMetersPerSecond +=
                (targetSwimVelocity - loco.verticalVelocityMetersPerSecond) * std::min(1.0f, dt * 8.0f);
        } else {
            const float relativeVerticalVelocity =
                loco.verticalVelocityMetersPerSecond - waveVerticalVelocityMetersPerSecond;
            const float netBuoyancyAcceleration =
                (buoyancyAccelerationRatio - 1.0f) * gravity - verticalDampingPerSecond * relativeVerticalVelocity;
            loco.verticalVelocityMetersPerSecond =
                std::clamp(loco.verticalVelocityMetersPerSecond + netBuoyancyAcceleration * dt, -12.0f, 12.0f);
        }

        newFeetY = feetY + loco.verticalVelocityMetersPerSecond * dt;

        // Restore surface eye clearance whenever the player has NOT intentionally dived with C,
        // even if a wave crest briefly washed above eye level while holding W with downward pitch (#127 P2).
        if (!isIntentionallyDiving && !loco.isIntentionallySubmerged) {
            const float minimumUnintentionalFeetY =
                std::max(predictedLiquidSurfaceHeightMeters, sweptSurfaceHeightMeters + waveRiseLeadMeters) +
                kCameraSurfaceNearPlaneClearanceMeters - eyeHeight;
            if (newFeetY < minimumUnintentionalFeetY) {
                newFeetY = minimumUnintentionalFeetY;
                loco.verticalVelocityMetersPerSecond =
                    std::max(0.0f, std::max(loco.verticalVelocityMetersPerSecond, waveVerticalVelocityMetersPerSecond));
            }
        }

        if (loco.isIntentionallySubmerged && command.ascendInput >= -0.05f &&
            (newFeetY + eyeHeight) >= (predictedLiquidSurfaceHeightMeters - 0.05f)) {
            loco.isIntentionallySubmerged = false;
        }

        if (newFeetY <= solidSupportHeightMeters) {
            newFeetY = solidSupportHeightMeters;
            loco.verticalVelocityMetersPerSecond = std::max(0.0f, loco.verticalVelocityMetersPerSecond);
            loco.isGrounded = true;
        } else {
            loco.isGrounded = false;
        }
    } else {
        loco.isIntentionallySubmerged = false;
        // Solid-ground Walk/Jump/Gravity/Step-up.
        const bool atSampledFootPosition =
            std::abs(destinationEast - probe.patchCenterEastMeters) <= 1.0e-4f &&
            std::abs(destinationNorth - probe.patchCenterNorthMeters) <= 1.0e-4f;
        float effectiveSolidGroundY = groundY;
        if (!atSampledFootPosition && finalSolid.hasSample && finalSolid.isFullyCovered &&
            finalSolid.maxHeightMeters <= maxClimbableY) {
            effectiveSolidGroundY = finalSolid.maxHeightMeters;
        } else if (std::isfinite(probe.footCenterSurfaceHeightMeters) && probe.patchValidFlag >= 0.5f) {
            // If solid terrain dynamically rises > 0.28 m directly beneath the player center, lift cleanly (#127).
            effectiveSolidGroundY = std::max(effectiveSolidGroundY, probe.footCenterSurfaceHeightMeters);
        }
        if (finalSolid.hasSample && finalSolid.maxHeightMeters <= maxClimbableY) {
            effectiveSolidGroundY = std::max(effectiveSolidGroundY, finalSolid.maxHeightMeters);
        }

        const bool wasGrounded =
            loco.isGrounded || (feetY <= effectiveSolidGroundY + 0.08f && loco.verticalVelocityMetersPerSecond <= 0.15f);

        bool jumpedThisFrame = false;
        if (command.jumpPressed && wasGrounded) {
            loco.verticalVelocityMetersPerSecond = kPlayerJumpSpeedMetersPerSecond;
            loco.isGrounded = false;
            jumpedThisFrame = true;
        }

        if (!jumpedThisFrame && wasGrounded && std::abs(effectiveSolidGroundY - feetY) <= kPlayerStickToFloorStepDownMeters) {
            newFeetY = effectiveSolidGroundY;
            loco.verticalVelocityMetersPerSecond = 0.0f;
            loco.isGrounded = true;
        } else {
            loco.verticalVelocityMetersPerSecond =
                std::max(loco.verticalVelocityMetersPerSecond - gravity * dt, -65.0f);
            newFeetY = feetY + loco.verticalVelocityMetersPerSecond * dt;
            if (newFeetY <= effectiveSolidGroundY) {
                newFeetY = effectiveSolidGroundY;
                loco.verticalVelocityMetersPerSecond = 0.0f;
                loco.isGrounded = true;
            } else {
                loco.isGrounded = false;
            }
        }
    }

    if (std::abs(deltaEast) > 0.0f || std::abs(deltaNorth) > 0.0f) {
        world::moveSurfaceCameraAndReanchor(worldState, deltaEast, deltaNorth, 0.0f);
        cam.surfaceYawRadians = reprojectYawAfterAnchorTransport(
            cam.surfaceYawRadians,
            previousEastAxis,
            previousNorthAxis,
            worldState.surfaceAnchor.eastAxis,
            worldState.surfaceAnchor.northAxis
        );
    }
    cam.surfacePositionMeters.y = newFeetY + eyeHeight;
}

namespace {

bool doesProbeMatchTeleportRay(
    const gpu::GpuSurfaceProbeResult& probe,
    const glm::vec3& expectedOrigin,
    const glm::vec3& expectedDir,
    std::uint64_t expectedAnchorGen
) noexcept {
    if (!probe.hasCrosshairRaySample) {
        return false; // Origin-foot-only vertical nadir GPU probe never matches a crosshair teleport ray (#112 P2).
    }
    if (!probe.hasRayMetadata) {
        return true; // Synthetic CPU probe without GPU dispatch metadata.
    }
    const glm::vec3 probeOrigin{probe.probeRayOriginX, probe.probeRayOriginY, probe.probeRayOriginZ};
    const glm::vec3 probeDir{probe.probeRayDirX, probe.probeRayDirY, probe.probeRayDirZ};
    // Strict exact-ray match (<0.08 deg, <=5 cm origin): at 1 km altitude a 4 deg stale ray misses by ~70 m (#110 Finding 2).
    return (probe.probeAnchorGeneration == expectedAnchorGen) &&
           (glm::dot(probeDir, expectedDir) >= 0.999999f) &&
           (glm::length(probeOrigin - expectedOrigin) <= 0.05f);
}

bool executeCrosshairTeleportFromProbe(world::SimulationWorldState& worldState) {
    const auto& probe = worldState.latestSurfaceProbeResult;
    worldState.pendingCrosshairTeleport = false;
    const double currentCameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
    const double probeOriginHeightMeters = probe.hasRayMetadata
        ? static_cast<double>(probe.probeRayOriginY)
        : currentCameraHeightMeters;
    if (!probe.hasCrosshairRaySample ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(currentCameraHeightMeters) ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(probeOriginHeightMeters) ||
        probe.hitFoundFlag < 0.5f) {
        return false;
    }

    const auto& playerPositionMeters = worldState.cameraState.surfacePositionMeters;
    const float targetEastMeters = probe.hitEastMeters;
    const float targetNorthMeters = probe.hitNorthMeters;
    const float deltaEastMeters = targetEastMeters - playerPositionMeters.x;
    const float deltaNorthMeters = targetNorthMeters + playerPositionMeters.z;
    // Preserve the player's locomotion state when clicking almost straight down at their feet.
    constexpr float minimumHorizontalTeleportDistanceMeters = 0.25f;
    if (std::hypot(deltaEastMeters, deltaNorthMeters) < minimumHorizontalTeleportDistanceMeters) {
        return false;
    }

    const float safeLandingFeetY = probe.hitSurfaceHeightMeters + 0.15f;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;
    worldState.playerLocomotion.isIntentionallySubmerged = false;

    if (std::hypot(targetEastMeters, targetNorthMeters) <= 12000.0f) {
        world::moveSurfaceCameraAndReanchor(worldState, deltaEastMeters, deltaNorthMeters, 0.0f);
        worldState.cameraState.surfacePositionMeters.y =
            safeLandingFeetY + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    } else {
        const auto targetAnchor = voxel::advanceSurfaceAnchorByLocalMeters(
            worldState.planetGrid,
            worldState.surfaceAnchor,
            static_cast<double>(targetEastMeters),
            static_cast<double>(targetNorthMeters)
        );
        world::landAtPlanetDirection(worldState, targetAnchor.anchorDirection);
    }
    return true;
}

} // namespace

bool teleportPlayerToCrosshairTarget(world::SimulationWorldState& worldState) {
    const double cameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(cameraHeightMeters)) {
        worldState.pendingCrosshairTeleport = false;
        return false;
    }
    const auto& probe = worldState.latestSurfaceProbeResult;
    const glm::vec3 curOrigin = worldState.cameraState.surfacePositionMeters;
    const glm::vec3 curDir = camera::computeSurfaceForwardDirection(worldState.cameraState);

    if (worldState.pendingCrosshairTeleport &&
        worldState.pendingTeleportAnchorGeneration == worldState.surfaceAnchorGeneration &&
        doesProbeMatchTeleportRay(
            probe,
            worldState.pendingTeleportRayOriginMeters,
            worldState.pendingTeleportRayDirectionUnit,
            worldState.pendingTeleportAnchorGeneration
        )) {
        return executeCrosshairTeleportFromProbe(worldState);
    }

    if (doesProbeMatchTeleportRay(probe, curOrigin, curDir, worldState.surfaceAnchorGeneration)) {
        return executeCrosshairTeleportFromProbe(worldState);
    }

    // Store the exact clicked ray so resolveSurfaceProbeRayForFrame dispatches it on the very next GPU frame (#110).
    worldState.pendingCrosshairTeleport = true;
    worldState.pendingTeleportRayOriginMeters = curOrigin;
    worldState.pendingTeleportRayDirectionUnit = curDir;
    worldState.pendingTeleportAnchorGeneration = worldState.surfaceAnchorGeneration;
    return false;
}

bool completePendingCrosshairTeleport(world::SimulationWorldState& worldState) {
    if (!worldState.pendingCrosshairTeleport) {
        return false;
    }
    const double currentCameraHeightMeters = static_cast<double>(worldState.cameraState.surfacePositionMeters.y);
    const double pendingOriginHeightMeters = static_cast<double>(worldState.pendingTeleportRayOriginMeters.y);
    if (worldState.activeViewMode != camera::ViewMode::SurfaceVoxels ||
        worldState.pendingTeleportAnchorGeneration != worldState.surfaceAnchorGeneration ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(currentCameraHeightMeters) ||
        !gpu::isLocalSurfaceDomainsVisibleAtCameraHeight(pendingOriginHeightMeters)) {
        worldState.pendingCrosshairTeleport = false;
        return false;
    }
    if (!doesProbeMatchTeleportRay(
            worldState.latestSurfaceProbeResult,
            worldState.pendingTeleportRayOriginMeters,
            worldState.pendingTeleportRayDirectionUnit,
            worldState.pendingTeleportAnchorGeneration
        )) {
        return false;
    }
    return executeCrosshairTeleportFromProbe(worldState);
}

camera::CameraRay resolveSurfaceProbeRayForFrame(
    const world::SimulationWorldState& worldState,
    float viewportAspectRatio
) noexcept {
    if (worldState.activeViewMode == camera::ViewMode::SurfaceVoxels &&
        worldState.pendingCrosshairTeleport &&
        worldState.pendingTeleportAnchorGeneration == worldState.surfaceAnchorGeneration) {
        return camera::CameraRay{
            worldState.pendingTeleportRayOriginMeters,
            worldState.pendingTeleportRayDirectionUnit,
        };
    }
    return camera::computeCameraRayFromNormalizedScreen(
        worldState.cameraState,
        camera::ViewMode::SurfaceVoxels,
        viewportAspectRatio,
        0.5f,
        0.5f
    );
}

} // namespace derivean::engine::player
