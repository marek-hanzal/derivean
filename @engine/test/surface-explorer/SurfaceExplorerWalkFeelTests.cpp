#include "surface-explorer/SurfaceExplorerWalkFeelTests.hpp"

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceExplorer;

constexpr double earthGravityMetersPerSecondSquared = 9.81;
constexpr double frameStepSeconds = 1.0 / 60.0;

[[nodiscard]] double readRadialEyeElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                  const SurfaceRelief& relief) noexcept {
    const auto view = readSurfaceExplorerView(explorer, radiusMeters, &relief);
    const double radialLength = glm::length(view.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0});
    return radialLength - radiusMeters;
}

template <typename HeightRule>
[[nodiscard]] SurfaceRelief buildVoxelPatchRelief(const SurfaceExplorer& anchor, double radiusMeters,
                                                  HeightRule&& heightAtEastMeters) {
    constexpr std::uint32_t sideCells = 128U;
    constexpr double spacingMeters = surfaceVoxelHeightMeters;
    constexpr double halfExtentMeters = 0.5 * static_cast<double>(sideCells) * spacingMeters;

    auto flowSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    flowSnapshot->centerDirectionUnit = anchor.up;
    flowSnapshot->eastAxisUnit = anchor.east;
    flowSnapshot->southAxisUnit = anchor.south;
    flowSnapshot->planetRadiusMeters = radiusMeters;
    flowSnapshot->minimumNormalDot = 0.999;
    flowSnapshot->gridSideCells = sideCells;
    flowSnapshot->cellSpacingMeters = spacingMeters;
    flowSnapshot->halfExtentMeters = halfExtentMeters;
    flowSnapshot->edgeBlendMarginMeters = 0.0;
    flowSnapshot->patchRevision = 1U;
    flowSnapshot->hasActiveMobileFlow = true;

    const std::size_t totalCells = static_cast<std::size_t>(sideCells) * static_cast<std::size_t>(sideCells);
    flowSnapshot->surfaceElevationMeters.resize(totalCells, 0.0);
    flowSnapshot->temperatureKelvin.assign(totalCells, 288.0f);
    flowSnapshot->matteAlbedoRgb.assign(totalCells, defaultMatteSurfaceAlbedoRgb);

    double minimumElevation = 0.0;
    double maximumElevation = 0.0;
    for (std::uint32_t rowIndex = 0U; rowIndex < sideCells; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < sideCells; ++columnIndex) {
            const double eastMeters = (static_cast<double>(columnIndex) + 0.5) * spacingMeters - halfExtentMeters;
            const double heightMeters = heightAtEastMeters(eastMeters);
            const std::size_t flatIndex =
                static_cast<std::size_t>(rowIndex) * static_cast<std::size_t>(sideCells) + columnIndex;
            flowSnapshot->surfaceElevationMeters[flatIndex] = heightMeters;
            minimumElevation = std::min(minimumElevation, heightMeters);
            maximumElevation = std::max(maximumElevation, heightMeters);
        }
    }
    flowSnapshot->minimumElevationMeters = minimumElevation;
    flowSnapshot->maximumElevationMeters = maximumElevation;

    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    std::vector<double> baseElevations(grid->totalCellCount, 0.0);
    return SurfaceRelief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(
            buildPlanetarySurfaceRelief(grid, radiusMeters, baseElevations)),
        .localFlow = flowSnapshot,
        .revision = 1U,
    };
}

[[nodiscard]] double eightStepStaircaseHeightMeters(double eastMeters) noexcept {
    constexpr double staircaseStartEastMeters = 0.5;
    constexpr double treadWidthMeters = 0.5;
    constexpr int totalSteps = 8;
    if (eastMeters < staircaseStartEastMeters) {
        return 0.0;
    }
    const int stepIndex = std::min(
        totalSteps, 1 + static_cast<int>(std::floor((eastMeters - staircaseStartEastMeters) / treadWidthMeters)));
    return static_cast<double>(stepIndex) * surfaceVoxelHeightMeters;
}

bool checkSmoothStaircaseAscentAndDescent() {
    const double radiusMeters = defaultPlanetReferenceRadiusMeters;
    const SurfaceExplorer anchor = placeSurfaceExplorer({0.0, 0.0, 1.0});
    const SurfaceRelief relief = buildVoxelPatchRelief(anchor, radiusMeters, eightStepStaircaseHeightMeters);

    SurfaceExplorer explorer = anchor;
    explorer.yawRadians = 0.5 * std::numbers::pi;
    explorer.pitchRadians = 0.0;
    explorer.chartMeters = {-1.0, 0.0};
    settleSurfaceLanding(explorer, radiusMeters, relief);

    SurfacePlayerCollision collision;
    SurfaceMotion walking{};
    walking.forward = 1.0;

    double previousEyeElevation = readRadialEyeElevationMeters(explorer, radiusMeters, relief);
    double previousFeetElevation =
        readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief) + explorer.altitudeMeters;
    double maximumSingleFrameEyeRiseMeters = 0.0;
    double maximumSingleFramePhysicalStepMeters = 0.0;

    for (int frameIndex = 0; frameIndex < 110; ++frameIndex) {
        advanceSurfaceExplorer(collision, explorer, walking, radiusMeters, earthGravityMetersPerSecondSquared,
                               maximumSurfaceAltitudeMeters, frameStepSeconds, &relief);
        const double groundElevation = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief);
        const double expectedGroundElevation =
            sampleSurfaceReliefElevationMeters(relief, surfaceGroundDirection(explorer, radiusMeters));
        if (std::abs(groundElevation - expectedGroundElevation) > 1.0e-12) {
            std::fprintf(stderr, "Walk feel test: ground elevation readout drifted (actual=%.6f expected=%.6f).\n",
                         groundElevation, expectedGroundElevation);
            return false;
        }
        const double feetElevation = groundElevation + explorer.altitudeMeters;
        const double eyeElevation = readRadialEyeElevationMeters(explorer, radiusMeters, relief);
        const double eyeDelta = eyeElevation - previousEyeElevation;
        if (eyeDelta < -1.0e-5) {
            std::fprintf(stderr, "Walk feel test: non-monotonic eye rise during stair ascent (delta=%.6f).\n",
                         eyeDelta);
            return false;
        }
        maximumSingleFrameEyeRiseMeters = std::max(maximumSingleFrameEyeRiseMeters, eyeDelta);
        maximumSingleFramePhysicalStepMeters =
            std::max(maximumSingleFramePhysicalStepMeters, feetElevation - previousFeetElevation);
        previousEyeElevation = eyeElevation;
        previousFeetElevation = feetElevation;
    }

    constexpr double expectedTopElevationMeters = 8.0 * surfaceVoxelHeightMeters;
    const double maximumAllowedSingleFrameEyeDeltaMeters = 0.35 * surfaceVoxelHeightMeters;
    const double topFeetElevation =
        readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief) + explorer.altitudeMeters;
    if (std::abs(topFeetElevation - expectedTopElevationMeters) > 1.0e-3 ||
        maximumSingleFramePhysicalStepMeters < 0.9 * surfaceVoxelHeightMeters ||
        maximumSingleFrameEyeRiseMeters >= maximumAllowedSingleFrameEyeDeltaMeters) {
        std::fprintf(stderr,
                     "Walk feel test: staircase ascent failed (topFeet=%.4f expected=%.4f physicalStep=%.4f "
                     "maxEyeJump=%.4f).\n",
                     topFeetElevation, expectedTopElevationMeters, maximumSingleFramePhysicalStepMeters,
                     maximumSingleFrameEyeRiseMeters);
        return false;
    }

    // Release movement keys on the top landing: verify smooth deceleration and complete visual settling.
    const glm::dvec2 stopStartChart = explorer.chartMeters;
    SurfaceMotion stationary{};
    for (int frameIndex = 0; frameIndex < 45; ++frameIndex) {
        advanceSurfaceExplorer(collision, explorer, stationary, radiusMeters, earthGravityMetersPerSecondSquared,
                               maximumSurfaceAltitudeMeters, frameStepSeconds, &relief);
    }
    const double stoppingCoastMeters = glm::length(explorer.chartMeters - stopStartChart);
    const double settledEyeElevation = readRadialEyeElevationMeters(explorer, radiusMeters, relief);
    if (!(stoppingCoastMeters > 0.05 && stoppingCoastMeters < 0.55) ||
        glm::length(explorer.horizontalVelocityMetersPerSecond) > 1.0e-6 ||
        std::abs(explorer.stepSmoothingOffsetMeters) > 1.0e-3 ||
        std::abs(settledEyeElevation - (expectedTopElevationMeters + eyeHeightMeters)) > 1.0e-3) {
        std::fprintf(stderr,
                     "Walk feel test: top landing settle failed (coast=%.4f speed=%.4f offset=%.5f eye=%.4f).\n",
                     stoppingCoastMeters, glm::length(explorer.horizontalVelocityMetersPerSecond),
                     explorer.stepSmoothingOffsetMeters, settledEyeElevation);
        return false;
    }

    // Turn around and walk continuously down the 8-step staircase at 60 frames per second.
    explorer.yawRadians = -0.5 * std::numbers::pi;
    previousEyeElevation = readRadialEyeElevationMeters(explorer, radiusMeters, relief);
    double maximumSingleFrameEyeDropMeters = 0.0;
    for (int frameIndex = 0; frameIndex < 120; ++frameIndex) {
        advanceSurfaceExplorer(collision, explorer, walking, radiusMeters, earthGravityMetersPerSecondSquared,
                               maximumSurfaceAltitudeMeters, frameStepSeconds, &relief);
        if (!explorer.grounded || explorer.landingDipOffsetMeters != 0.0) {
            std::fprintf(stderr,
                         "Walk feel test: stair descent lost ground contact or fired landing dip (frame=%d "
                         "grounded=%d dip=%.4f).\n",
                         frameIndex, explorer.grounded ? 1 : 0, explorer.landingDipOffsetMeters);
            return false;
        }
        const double eyeElevation = readRadialEyeElevationMeters(explorer, radiusMeters, relief);
        const double eyeDrop = previousEyeElevation - eyeElevation;
        if (eyeDrop < -1.0e-5) {
            std::fprintf(stderr, "Walk feel test: non-monotonic eye descent (drop=%.6f).\n", eyeDrop);
            return false;
        }
        maximumSingleFrameEyeDropMeters = std::max(maximumSingleFrameEyeDropMeters, eyeDrop);
        previousEyeElevation = eyeElevation;
    }
    const double bottomFeetElevation =
        readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief) + explorer.altitudeMeters;
    if (std::abs(bottomFeetElevation) > 1.0e-3 ||
        maximumSingleFrameEyeDropMeters >= maximumAllowedSingleFrameEyeDeltaMeters) {
        std::fprintf(stderr, "Walk feel test: stair descent failed (bottomFeet=%.4f maxEyeDrop=%.4f).\n",
                     bottomFeetElevation, maximumSingleFrameEyeDropMeters);
        return false;
    }
    std::printf("  [walk-feel] 8-step %.3f meter staircase | physicalStep=%.4f meters | maximumEyeAscent=%.4f meters | "
                "maximumEyeDescent=%.4f meters | coast=%.3f meters\n",
                surfaceVoxelHeightMeters, maximumSingleFramePhysicalStepMeters, maximumSingleFrameEyeRiseMeters,
                maximumSingleFrameEyeDropMeters, stoppingCoastMeters);
    return true;
}

bool checkCliffDetachAndMaximumWalkingStep() {
    const double radiusMeters = defaultPlanetReferenceRadiusMeters;
    const SurfaceExplorer anchor = placeSurfaceExplorer({0.0, 0.0, 1.0});
    constexpr double plateauElevationMeters = 2.0;
    constexpr double climbableStepHeightMeters = maximumWalkingStepLayers * surfaceVoxelHeightMeters;
    const SurfaceRelief relief = buildVoxelPatchRelief(anchor, radiusMeters, [](double eastMeters) noexcept {
        if (eastMeters < -1.5) {
            return plateauElevationMeters - climbableStepHeightMeters;
        }
        if (eastMeters < 0.5) {
            return plateauElevationMeters;
        }
        return 0.0;
    });

    SurfaceExplorer explorer = anchor;
    explorer.yawRadians = 0.5 * std::numbers::pi;
    explorer.pitchRadians = 0.0;
    explorer.chartMeters = {-3.0, 0.0};
    settleSurfaceLanding(explorer, radiusMeters, relief);

    SurfacePlayerCollision collision;
    SurfaceMotion walking{};
    walking.forward = 1.0;

    bool climbedMaximumStep = false;
    bool detachedOverCliff = false;
    double fastestFallSpeedMetersPerSecond = 0.0;
    double peakLandingDipMeters = 0.0;

    for (int frameIndex = 0; frameIndex < 140; ++frameIndex) {
        advanceSurfaceExplorer(collision, explorer, walking, radiusMeters, earthGravityMetersPerSecondSquared,
                               maximumSurfaceAltitudeMeters, frameStepSeconds, &relief);
        const double feetElevation =
            readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief) + explorer.altitudeMeters;
        if (explorer.grounded && std::abs(feetElevation - plateauElevationMeters) < 1.0e-3) {
            climbedMaximumStep = true;
        }
        if (climbedMaximumStep && !explorer.grounded && explorer.altitudeMeters > 0.4) {
            detachedOverCliff = true;
        }
        fastestFallSpeedMetersPerSecond =
            std::max(fastestFallSpeedMetersPerSecond, -explorer.radialVelocityMetersPerSecond);
        peakLandingDipMeters = std::max(peakLandingDipMeters, -explorer.landingDipOffsetMeters);
    }

    const double finalFeetElevation =
        readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief) + explorer.altitudeMeters;
    if (!climbedMaximumStep || !detachedOverCliff || fastestFallSpeedMetersPerSecond < 4.5 ||
        std::abs(finalFeetElevation) > 1.0e-3 || peakLandingDipMeters < 0.08) {
        std::fprintf(stderr,
                     "Walk feel test: cliff drop / %.3f m step check failed (climbed=%d detached=%d fallSpeed=%.2f "
                     "finalFeet=%.3f dip=%.4f).\n",
                     climbableStepHeightMeters, climbedMaximumStep ? 1 : 0, detachedOverCliff ? 1 : 0,
                     fastestFallSpeedMetersPerSecond, finalFeetElevation, peakLandingDipMeters);
        return false;
    }

    // Verify a ledge taller than maximumWalkingStepLayers blocks automatic walking step-up.
    constexpr double unwalkableLedgeHeightMeters = (maximumWalkingStepLayers + 1) * surfaceVoxelHeightMeters;
    const SurfaceRelief ledgeRelief = buildVoxelPatchRelief(anchor, radiusMeters, [](double eastMeters) noexcept {
        return eastMeters >= 0.0 ? unwalkableLedgeHeightMeters : 0.0;
    });
    SurfaceExplorer blockedExplorer = anchor;
    blockedExplorer.yawRadians = 0.5 * std::numbers::pi;
    blockedExplorer.pitchRadians = 0.0;
    blockedExplorer.chartMeters = {-1.0, 0.0};
    settleSurfaceLanding(blockedExplorer, radiusMeters, ledgeRelief);
    SurfacePlayerCollision ledgeCollision;
    for (int frameIndex = 0; frameIndex < 60; ++frameIndex) {
        advanceSurfaceExplorer(ledgeCollision, blockedExplorer, walking, radiusMeters,
                               earthGravityMetersPerSecondSquared, maximumSurfaceAltitudeMeters, frameStepSeconds,
                               &ledgeRelief);
    }
    const double blockedFeetElevation =
        readSurfaceExplorerGroundElevationMeters(blockedExplorer, radiusMeters, &ledgeRelief) +
        blockedExplorer.altitudeMeters;
    if (blockedFeetElevation > 0.05) {
        std::fprintf(stderr, "Walk feel test: unwalkable %.3f m ledge was climbed without jumping (feet=%.3f m).\n",
                     unwalkableLedgeHeightMeters, blockedFeetElevation);
        return false;
    }
    return true;
}

bool checkLowOverhangCeilingClampForLayers(std::int32_t overhangCeilingLayer) {
    const double radiusMeters = defaultPlanetReferenceRadiusMeters;
    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    const std::uint32_t outsideCellIndex = 0U;
    const std::uint32_t overhangCellIndex = grid->cellNeighborIndices[outsideCellIndex][0U];

    std::vector<double> elevations(grid->totalCellCount, 0.0);
    PlanetarySurfaceRelief planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, {}, {}, false);
    planetary.cellColumns[outsideCellIndex] = SurfaceVoxelColumn{.topLayer = 0, .floorLayer = 0, .ceilingLayer = 0};
    planetary.cellColumns[overhangCellIndex] =
        SurfaceVoxelColumn{.topLayer = 40, .floorLayer = 0, .ceilingLayer = overhangCeilingLayer};
    refreshPlanetarySurfaceReliefBounds(planetary);

    const SurfaceRelief relief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(std::move(planetary)),
        .revision = 1U,
    };

    const auto& outsideDirectionRaw = grid->cellDirections[outsideCellIndex];
    const auto& overhangDirectionRaw = grid->cellDirections[overhangCellIndex];
    const glm::dvec3 outsideDirection{outsideDirectionRaw.coordinateX, outsideDirectionRaw.coordinateY,
                                      outsideDirectionRaw.coordinateZ};
    const glm::dvec3 overhangDirection{overhangDirectionRaw.coordinateX, overhangDirectionRaw.coordinateY,
                                       overhangDirectionRaw.coordinateZ};
    const glm::dvec3 boundaryDirection = glm::normalize(outsideDirection + overhangDirection);
    const glm::dvec3 stepInDirection =
        glm::normalize(overhangDirection - glm::dot(overhangDirection, boundaryDirection) * boundaryDirection);
    const double startBackoffMeters = 0.45 + surfaceVoxelHeightMeters;
    const glm::dvec3 startDirection =
        glm::normalize(boundaryDirection - stepInDirection * (startBackoffMeters / radiusMeters));

    SurfaceExplorer explorer = placeSurfaceExplorer(startDirection);
    settleSurfaceLanding(explorer, radiusMeters, relief);
    const double localEastComponent = glm::dot(stepInDirection, explorer.east);
    const double localSouthComponent = glm::dot(stepInDirection, explorer.south);
    const double targetChartYaw = std::atan2(localEastComponent, -localSouthComponent);
    explorer.yawRadians =
        std::remainder(targetChartYaw - explorer.terrainChartYawOffsetRadians.value_or(0.0), 2.0 * std::numbers::pi);
    explorer.pitchRadians = 0.0;
    // Simulate walking straight into a low overhang mouth with active upward step-smoothing carryover.
    explorer.stepSmoothingOffsetMeters = 0.35;

    SurfacePlayerCollision collision;
    SurfaceMotion walking{};
    walking.forward = 1.0;

    const double ceilingElevationMeters = overhangCeilingLayer * surfaceVoxelHeightMeters;
    const double allowedMaximumEyeMeters = ceilingElevationMeters - eyeCeilingClearanceMeters;
    bool enteredOverhangGap = false;
    bool verifiedActiveClamp = false;
    double maximumObservedOverhangEyeMeters = 0.0;

    for (int frameIndex = 0; frameIndex < 60; ++frameIndex) {
        if (explorer.insideSurfaceGap && !verifiedActiveClamp) {
            // Re-inject a large upward step-smoothing spike under the overhang to verify strict clamping.
            explorer.stepSmoothingOffsetMeters = 0.35;
            verifiedActiveClamp = true;
        }
        advanceSurfaceExplorer(collision, explorer, walking, radiusMeters, earthGravityMetersPerSecondSquared,
                               maximumSurfaceAltitudeMeters, frameStepSeconds, &relief);
        if (explorer.insideSurfaceGap) {
            enteredOverhangGap = true;
            const double groundElevation = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief);
            const double eyeElevation = readRadialEyeElevationMeters(explorer, radiusMeters, relief);
            const double rawEyeFromOffset =
                groundElevation + explorer.altitudeMeters + eyeHeightMeters + explorer.stepSmoothingOffsetMeters;
            maximumObservedOverhangEyeMeters = std::max(maximumObservedOverhangEyeMeters, eyeElevation);
            if (std::abs(groundElevation) > 1.0e-9 || eyeElevation > allowedMaximumEyeMeters + 1.0e-6 ||
                rawEyeFromOffset > allowedMaximumEyeMeters + 1.0e-6) {
                std::fprintf(stderr,
                             "Walk feel test: overhang eye clipped ceiling (ceiling=%.3f allowed=%.3f eye=%.4f "
                             "raw=%.4f ground=%.4f).\n",
                             ceilingElevationMeters, allowedMaximumEyeMeters, eyeElevation, rawEyeFromOffset,
                             groundElevation);
                return false;
            }
        }
    }
    if (!enteredOverhangGap || !verifiedActiveClamp) {
        std::fprintf(stderr, "Walk feel test: explorer never entered overhang gap (ceiling=%.3f meters).\n",
                     ceilingElevationMeters);
        return false;
    }
    std::printf("  [walk-feel] overhang ceiling=%.3f meters | allowedMaximumEye=%.3f meters | "
                "observedMaximumEye=%.4f meters\n",
                ceilingElevationMeters, allowedMaximumEyeMeters, maximumObservedOverhangEyeMeters);
    return true;
}

bool checkLandingKneeCompressionDip() {
    const double radiusMeters = defaultPlanetReferenceRadiusMeters;
    const SurfaceExplorer anchor = placeSurfaceExplorer({0.0, 0.0, 1.0});
    const SurfaceRelief flatRelief = buildVoxelPatchRelief(anchor, radiusMeters, [](double) noexcept {
        return 0.0;
    });

    auto measureLanding = [&](bool fromJump, double dropHeightMeters, double& peakDipOut, double& timeToPeakSecondsOut,
                              double& lowestEyeOut) -> bool {
        SurfaceExplorer explorer = anchor;
        settleSurfaceLanding(explorer, radiusMeters, flatRelief);
        SurfacePlayerCollision collision;
        SurfaceMotion stationary{};
        if (fromJump) {
            SurfaceMotion jumpMotion{};
            jumpMotion.jump = true;
            advanceSurfaceExplorer(collision, explorer, jumpMotion, radiusMeters, earthGravityMetersPerSecondSquared,
                                   maximumSurfaceAltitudeMeters, frameStepSeconds, &flatRelief);
        } else {
            explorer.altitudeMeters = dropHeightMeters;
            explorer.grounded = false;
        }

        bool landed = false;
        double secondsSinceLanding = 0.0;
        double peakDip = 0.0;
        double timeToPeak = 0.0;
        double lowestEye = 100.0;
        for (int frameIndex = 0; frameIndex < 360; ++frameIndex) {
            const bool wasGrounded = explorer.grounded;
            advanceSurfaceExplorer(collision, explorer, stationary, radiusMeters, earthGravityMetersPerSecondSquared,
                                   maximumSurfaceAltitudeMeters, frameStepSeconds, &flatRelief);
            if (!wasGrounded && explorer.grounded && !landed) {
                landed = true;
                secondsSinceLanding = frameStepSeconds;
            } else if (landed) {
                secondsSinceLanding += frameStepSeconds;
            }
            if (explorer.landingDipOffsetMeters > 1.0e-9) {
                std::fprintf(stderr, "Walk feel test: landing dip overshot upward (%.6f).\n",
                             explorer.landingDipOffsetMeters);
                return false;
            }
            const double dipDepth = -explorer.landingDipOffsetMeters;
            if (dipDepth > peakDip) {
                peakDip = dipDepth;
                timeToPeak = secondsSinceLanding;
            }
            if (landed) {
                const double groundElevation =
                    readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &flatRelief);
                if (std::abs(groundElevation) > 1.0e-12 || explorer.altitudeMeters > 1.0e-9) {
                    std::fprintf(stderr, "Walk feel test: landing dip mutated physical ground/altitude.\n");
                    return false;
                }
                lowestEye = std::min(lowestEye, readRadialEyeElevationMeters(explorer, radiusMeters, flatRelief));
            }
        }
        if (!landed || std::abs(explorer.landingDipOffsetMeters) > 1.0e-4 ||
            std::abs(explorer.landingDipVelocityMetersPerSecond) > 1.0e-3) {
            std::fprintf(stderr, "Walk feel test: landing dip failed to recover cleanly (landed=%d offset=%.5f).\n",
                         landed ? 1 : 0, explorer.landingDipOffsetMeters);
            return false;
        }
        peakDipOut = peakDip;
        timeToPeakSecondsOut = timeToPeak;
        lowestEyeOut = lowestEye;
        return true;
    };

    double jumpPeakDip = 0.0;
    double jumpTimeToPeak = 0.0;
    double jumpLowestEye = 0.0;
    double highFallPeakDip = 0.0;
    double highFallTimeToPeak = 0.0;
    double highFallLowestEye = 0.0;
    double extremeFallPeakDip = 0.0;
    double extremeFallTimeToPeak = 0.0;
    double extremeFallLowestEye = 0.0;

    if (!measureLanding(true, 0.0, jumpPeakDip, jumpTimeToPeak, jumpLowestEye) ||
        !measureLanding(false, 12.0, highFallPeakDip, highFallTimeToPeak, highFallLowestEye) ||
        !measureLanding(false, 80.0, extremeFallPeakDip, extremeFallTimeToPeak, extremeFallLowestEye)) {
        return false;
    }

    if (!(jumpPeakDip >= 0.05 && jumpPeakDip <= 0.085) || !(highFallPeakDip > jumpPeakDip + 0.15) ||
        !(extremeFallPeakDip >= highFallPeakDip && extremeFallPeakDip <= maximumLandingDipMeters + 1.0e-6) ||
        !(jumpTimeToPeak >= 0.045 && jumpTimeToPeak <= 0.095) ||
        !(extremeFallLowestEye >= minimumEyeClearanceAboveFloorMeters - 1.0e-6)) {
        std::fprintf(stderr,
                     "Walk feel test: landing dip bounds failed (jump=%.4f@%.3fs high=%.4f extreme=%.4f "
                     "lowestEye=%.3f).\n",
                     jumpPeakDip, jumpTimeToPeak, highFallPeakDip, extremeFallPeakDip, extremeFallLowestEye);
        return false;
    }

    // Verify flight toggle and teleport cleanly zero all visual offsets and velocities.
    SurfaceExplorer resetCheck = anchor;
    resetCheck.stepSmoothingOffsetMeters = -0.18;
    resetCheck.landingDipOffsetMeters = -0.22;
    resetCheck.landingDipVelocityMetersPerSecond = -1.4;
    resetCheck.horizontalVelocityMetersPerSecond = {3.2, -1.1};
    toggleSurfaceFlight(resetCheck);
    if (resetCheck.stepSmoothingOffsetMeters != 0.0 || resetCheck.landingDipOffsetMeters != 0.0 ||
        resetCheck.landingDipVelocityMetersPerSecond != 0.0 ||
        glm::length(resetCheck.horizontalVelocityMetersPerSecond) != 0.0) {
        std::fprintf(stderr, "Walk feel test: toggleSurfaceFlight did not reset visual offsets.\n");
        return false;
    }
    resetCheck.stepSmoothingOffsetMeters = 0.12;
    resetCheck.landingDipOffsetMeters = -0.15;
    const SurfaceExplorer relocated = relocateSurfaceExplorer(resetCheck, {0.0, 1.0, 0.0}, radiusMeters);
    if (relocated.stepSmoothingOffsetMeters != 0.0 || relocated.landingDipOffsetMeters != 0.0 ||
        relocated.landingDipVelocityMetersPerSecond != 0.0) {
        std::fprintf(stderr, "Walk feel test: relocateSurfaceExplorer did not reset visual offsets.\n");
        return false;
    }

    std::printf("  [walk-feel] landing dip | jump=%.4f meters (peak at %.3f seconds) | 12 meter fall=%.4f meters | "
                "80 meter fall=%.4f meters | lowestEye=%.3f meters\n",
                jumpPeakDip, jumpTimeToPeak, highFallPeakDip, extremeFallPeakDip, extremeFallLowestEye);
    return true;
}

} // namespace

bool checkSurfaceExplorerWalkFeel() {
    // Lowest voxel ceiling strictly clearing Jolt padded cylinder height (1.750 m) + contact tolerance:
    // 2.000 m (8 layers) at 0.25 m voxels, 1.875 m (15 layers) at 0.125 m voxels.
    const auto walkableLowCeilingLayer = static_cast<std::int32_t>(std::ceil((1.75 + 0.01) / surfaceVoxelHeightMeters));
    return checkSmoothStaircaseAscentAndDescent() && checkCliffDetachAndMaximumWalkingStep() &&
           checkLowOverhangCeilingClampForLayers(walkableLowCeilingLayer) && checkLandingKneeCompressionDip();
}

} // namespace derivean::engine::test
