#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <expected>
#include <glm/geometric.hpp>
#include <memory>
#include <string>

namespace derivean::engine::test {

// Verifies that planetView::inspectPosition and sampleAuthoritativeSurfaceDatum incorporate active live SWE flows from
// SurfaceRelief: emergent coastal non-water flow raises surface radius, skin temperature, and liquid fraction while
// clearing water depth; untouched ocean inside the same 128 m disk keeps static ocean readings; coastal liquid-water
// drawdown clears water depth and drops the surface datum to the exposed seabed.
[[nodiscard]] inline bool checkLiveSurfaceFlowPositionInspection(const planetRun::Snapshot& snapshot,
                                                                 std::uint32_t oceanCell) {
    using namespace surfaceExplorer;
    const auto* columns = snapshot.columns();
    if (columns == nullptr || !columns->grid || oceanCell >= columns->columnCount()) {
        return false;
    }
    const core::Vector3Double oceanDirection = columns->grid->cellDirections[oceanCell];
    const glm::dvec3 centerUnit =
        glm::normalize(glm::dvec3{oceanDirection.coordinateX, oceanDirection.coordinateY, oceanDirection.coordinateZ});
    glm::dvec3 eastAxisUnit{};
    glm::dvec3 northAxisUnit{};
    detail::computeSphericalEastNorthAxes(centerUnit, eastAxisUnit, northAxisUnit);
    const glm::dvec3 southAxisUnit = -northAxisUnit;
    const double radiusMeters = snapshot.reference.meanSurfaceRadiusMeters > 0.0
                                    ? snapshot.reference.meanSurfaceRadiusMeters
                                    : columns->parameters.referenceRadiusMeters;

    const auto offsetDirection = [&](double eastMeters) noexcept -> core::Vector3Double {
        const glm::dvec3 shifted = glm::normalize(centerUnit + (eastMeters / radiusMeters) * eastAxisUnit);
        return core::Vector3Double{shifted.x, shifted.y, shifted.z};
    };

    const auto baseOceanDatum = sampleAuthoritativeSurfaceDatum(snapshot, oceanDirection, true);
    const core::Vector3Double activeFlowDirection = offsetDirection(16.0);
    const core::Vector3Double untouchedOceanDirection = offsetDirection(-24.0);
    const auto baseActiveDatum = sampleAuthoritativeSurfaceDatum(snapshot, activeFlowDirection, true);
    const auto baseUntouchedDatum = sampleAuthoritativeSurfaceDatum(snapshot, untouchedOceanDirection, true);

    const auto makeBaseFlowPatch = [&](SurfaceFlowFluidKind fluidKind, std::uint32_t gridSideCells,
                                       double edgeBlendMarginMeters, std::uint64_t revision) {
        auto patch = std::make_shared<LocalSurfaceFlowSnapshot>();
        patch->fluidKind = fluidKind;
        patch->centerDirectionUnit = centerUnit;
        patch->eastAxisUnit = eastAxisUnit;
        patch->southAxisUnit = southAxisUnit;
        patch->planetRadiusMeters = radiusMeters;
        patch->cellSpacingMeters = 2.0;
        patch->halfExtentMeters = static_cast<double>(gridSideCells);
        patch->edgeBlendMarginMeters = edgeBlendMarginMeters;
        patch->minimumNormalDot = std::cos((patch->halfExtentMeters * 1.5) / radiusMeters);
        patch->gridSideCells = gridSideCells;
        patch->patchRevision = revision;
        patch->hasActiveMobileFlow = true;
        return patch;
    };
    auto makeHalfNonWaterFlow = [&]() {
        auto patch = makeBaseFlowPatch(SurfaceFlowFluidKind::Magma, 128U, 30.0, 1U);
        const std::size_t cellCount = 128U * 128U;
        const double emergentElevationMeters = baseActiveDatum.elevationMeters + 2.5;
        patch->surfaceElevationMeters.assign(cellCount, baseActiveDatum.elevationMeters);
        patch->temperatureKelvin.assign(cellCount, 288.0f);
        patch->bulkTemperatureKelvin.assign(cellCount, 288.0f);
        patch->liquidMassFraction.assign(cellCount, 0.0f);
        patch->mobileDepthMeters.assign(cellCount, 0.0f);
        patch->accretedBedThicknessMeters.assign(cellCount, 0.0f);
        patch->matteAlbedoRgb.assign(cellCount, glm::vec3{0.02f, 0.05f, 0.10f});
        patch->initialWaterMask.assign(cellCount, 0U);
        for (std::size_t row = 0U; row < 128U; ++row) {
            for (std::size_t column = 0U; column < 128U; ++column) {
                const double localEastMeters = -128.0 + (static_cast<double>(column) + 0.5) * 2.0;
                if (localEastMeters >= 0.0) {
                    const std::size_t cellIndex = row * 128U + column;
                    patch->surfaceElevationMeters[cellIndex] = emergentElevationMeters;
                    patch->temperatureKelvin[cellIndex] = 1'420.0f;
                    patch->bulkTemperatureKelvin[cellIndex] = 1'420.0f;
                    patch->liquidMassFraction[cellIndex] = 0.85f;
                    patch->mobileDepthMeters[cellIndex] = 2.5f;
                    patch->matteAlbedoRgb[cellIndex] = glm::vec3{0.06f, 0.05f, 0.04f};
                }
            }
        }
        return patch;
    };

    const auto makeRelief = [&](std::shared_ptr<const LocalSurfaceFlowSnapshot> localFlow, std::uint64_t revision) {
        return SurfaceRelief{.localFlow = std::move(localFlow),
                             .sourceRunIdentity = snapshot.runIdentity,
                             .sourceMatterRevision = snapshot.revision(),
                             .baseRevision = 1U,
                             .revision = revision};
    };
    const auto makeSurfaceAnchor = [&](const core::Vector3Double& direction, double surfaceRadiusMeters) {
        return planetView::Selection{
            .positionMeters = core::scaleVector(direction, surfaceRadiusMeters * (1.0 - 1.0e-12)),
            .surfaceDirectionUnit = direction,
            .columnIndex = oceanCell,
            .depthMeters = 0.0,
            .followsSurfaceDepth = true,
        };
    };

    struct ReprojectedProbe {
        std::expected<planetView::Selection, std::string> selection = std::unexpected(std::string{});
        planetView::Reading reading{};
    };

    const auto reprojectAndInspect = [&](const planetView::Selection& anchor, const SurfaceRelief& relief) {
        ReprojectedProbe probe{};
        probe.selection = planetView::selectAtDepth(snapshot, anchor, anchor.depthMeters, true, &relief);
        if (probe.selection) {
            probe.reading =
                planetView::inspectPosition(snapshot, probe.selection->positionMeters, true, nullptr, &relief);
        }
        return probe;
    };

    const SurfaceRelief liveNonWaterRelief = makeRelief(makeHalfNonWaterFlow(), 1U);
    const auto liveActiveDatum =
        sampleAuthoritativeSurfaceDatum(snapshot, activeFlowDirection, true, &liveNonWaterRelief);
    const auto liveUntouchedDatum =
        sampleAuthoritativeSurfaceDatum(snapshot, untouchedOceanDirection, true, &liveNonWaterRelief);
    const core::Vector3Double liveActiveContact =
        core::scaleVector(activeFlowDirection, liveActiveDatum.surfaceRadiusMeters * (1.0 - 1.0e-12));
    const core::Vector3Double liveUntouchedContact =
        core::scaleVector(untouchedOceanDirection, liveUntouchedDatum.surfaceRadiusMeters * (1.0 - 1.0e-12));
    const auto liveActiveReading =
        planetView::inspectPosition(snapshot, liveActiveContact, true, nullptr, &liveNonWaterRelief);
    const auto liveUntouchedReading =
        planetView::inspectPosition(snapshot, liveUntouchedContact, true, nullptr, &liveNonWaterRelief);
    const auto staticUntouchedReading = planetView::inspectPosition(snapshot, liveUntouchedContact, true);

    const bool activeNonWaterValid =
        liveActiveReading.occupied && liveActiveReading.surfaceAttribution.has_value() &&
        std::abs((liveActiveDatum.elevationMeters - baseActiveDatum.elevationMeters) - 2.5) < 0.05 &&
        std::abs(liveActiveReading.surfaceRadiusMeters - liveActiveDatum.surfaceRadiusMeters) < 1.0e-3 &&
        std::abs(liveActiveReading.temperatureKelvin - 1'420.0) < 5.0 &&
        std::abs(liveActiveReading.liquidMassFraction - 0.85) < 0.05 &&
        liveActiveReading.surfaceAttribution->waterDepthMeters == 0.0 &&
        liveActiveReading.surfaceAttribution->surfaceIceFraction == 0.0;
    const bool untouchedOceanValid =
        liveUntouchedReading.occupied && liveUntouchedReading.surfaceAttribution.has_value() &&
        std::abs(liveUntouchedDatum.elevationMeters - baseUntouchedDatum.elevationMeters) < 1.0e-6 &&
        std::abs(liveUntouchedReading.temperatureKelvin - staticUntouchedReading.temperatureKelvin) < 1.0e-4 &&
        liveUntouchedReading.surfaceAttribution->waterDepthMeters > 100.0;

    // Coastal liquid-water SWE drawdown over the same ocean column exposes the seabed and zeroes water depth.
    const auto makeWaterPatch = [&](double surfaceElevationMeters, float mobileDepthMeters, std::uint64_t revision) {
        auto patch = makeBaseFlowPatch(SurfaceFlowFluidKind::Water, 24U, 2.0, revision);
        patch->carriesObstacleAwareWaves = true;
        constexpr std::size_t drawdownCells = 24U * 24U;
        patch->surfaceElevationMeters.assign(drawdownCells, surfaceElevationMeters);
        patch->temperatureKelvin.assign(drawdownCells, 286.0f);
        patch->bulkTemperatureKelvin.assign(drawdownCells, 286.0f);
        patch->liquidMassFraction.assign(drawdownCells, 0.0f);
        patch->mobileDepthMeters.assign(drawdownCells, mobileDepthMeters);
        patch->accretedBedThicknessMeters.assign(drawdownCells, 0.0f);
        patch->matteAlbedoRgb.assign(drawdownCells, glm::vec3{0.25f, 0.22f, 0.18f});
        patch->initialWaterMask.assign(drawdownCells, 1U);
        patch->waveExposureFraction.assign(drawdownCells, 0.0f);
        patch->breakingFoamFraction.assign(drawdownCells, 0.0f);
        return patch;
    };
    const SurfaceRelief liveDrawdownRelief =
        makeRelief(makeWaterPatch(baseOceanDatum.elevationMeters - 5'000.0, 0.0f, 2U), 2U);
    const auto drawdownDatum = sampleAuthoritativeSurfaceDatum(snapshot, oceanDirection, true, &liveDrawdownRelief);
    const core::Vector3Double drawdownContact =
        core::scaleVector(oceanDirection, drawdownDatum.surfaceRadiusMeters * (1.0 - 1.0e-12));
    const auto drawdownReading =
        planetView::inspectPosition(snapshot, drawdownContact, true, nullptr, &liveDrawdownRelief);
    const bool drawdownValid = drawdownReading.occupied && drawdownReading.surfaceAttribution.has_value() &&
                               drawdownDatum.elevationMeters < baseOceanDatum.elevationMeters - 100.0 &&
                               drawdownReading.surfaceAttribution->waterDepthMeters == 0.0 &&
                               drawdownReading.surfaceAttribution->surfaceIceFraction == 0.0;

    // Stationary followsSurfaceDepth selection reprojection (+2.5 m emergent non-water flow, -2.0 m partial water
    // drawdown, and full seabed drawdown) plus interior 3D position selection depth parity without render prepare().
    const auto staticActiveAnchor = makeSurfaceAnchor(activeFlowDirection, baseActiveDatum.surfaceRadiusMeters);
    const auto staleActiveReading =
        planetView::inspectPosition(snapshot, staticActiveAnchor.positionMeters, true, nullptr, &liveNonWaterRelief);
    const auto reprojectedActive = reprojectAndInspect(staticActiveAnchor, liveNonWaterRelief);
    const core::Vector3Double interiorFlowProbeMeters =
        core::scaleVector(activeFlowDirection, liveActiveDatum.surfaceRadiusMeters - 1.5);
    const auto interiorFlowSelection =
        planetView::selectAtPosition(snapshot, interiorFlowProbeMeters, true, &liveNonWaterRelief);
    const auto interiorFlowReading =
        planetView::inspectPosition(snapshot, interiorFlowProbeMeters, true, nullptr, &liveNonWaterRelief);

    const SurfaceRelief livePartialDrawdownRelief =
        makeRelief(makeWaterPatch(baseOceanDatum.elevationMeters - 2.0, 14.0f, 3U), 3U);
    const auto staticOceanAnchor = makeSurfaceAnchor(oceanDirection, baseOceanDatum.surfaceRadiusMeters);
    const auto stalePartialReading = planetView::inspectPosition(snapshot, staticOceanAnchor.positionMeters, true,
                                                                 nullptr, &livePartialDrawdownRelief);
    const auto reprojectedPartial = reprojectAndInspect(staticOceanAnchor, livePartialDrawdownRelief);
    const auto reprojectedFull = reprojectAndInspect(staticOceanAnchor, liveDrawdownRelief);

    const bool selectionReprojectionValid =
        staleActiveReading.depthBelowSurfaceMeters > 2.0 && reprojectedActive.selection.has_value() &&
        reprojectedActive.selection->followsSurfaceDepth && reprojectedActive.selection->depthMeters == 0.0 &&
        reprojectedActive.reading.occupied && reprojectedActive.reading.depthBelowSurfaceMeters < 1.0e-3 &&
        std::abs(reprojectedActive.reading.temperatureKelvin - 1'420.0) < 5.0 &&
        reprojectedActive.reading.surfaceAttribution.has_value() &&
        reprojectedActive.reading.surfaceAttribution->waterDepthMeters == 0.0 && interiorFlowSelection.has_value() &&
        interiorFlowReading.occupied &&
        std::abs(interiorFlowSelection->depthMeters - interiorFlowReading.depthBelowSurfaceMeters) < 1.0e-6 &&
        std::abs(interiorFlowSelection->depthMeters - 1.5) < 0.05 && !stalePartialReading.occupied &&
        reprojectedPartial.selection.has_value() && reprojectedPartial.selection->depthMeters == 0.0 &&
        reprojectedPartial.reading.occupied && reprojectedPartial.reading.depthBelowSurfaceMeters < 1.0e-3 &&
        reprojectedFull.selection.has_value() && reprojectedFull.selection->depthMeters == 0.0 &&
        reprojectedFull.reading.occupied && reprojectedFull.reading.depthBelowSurfaceMeters < 1.0e-3 &&
        reprojectedFull.reading.surfaceAttribution.has_value() &&
        reprojectedFull.reading.surfaceAttribution->waterDepthMeters == 0.0;

    if (!activeNonWaterValid || !untouchedOceanValid || !drawdownValid || !selectionReprojectionValid) {
        std::fprintf(stderr,
                     "[FAIL] LiveFlowPositionInspection: active=%d untouched=%d drawdown=%d reproj=%d "
                     "(staleDepth=%.2f activeOcc=%d activeT=%.1f intSel=%.3f intRead=%.3f partialStaleOcc=%d "
                     "partialOcc=%d fullOcc=%d)\n",
                     activeNonWaterValid ? 1 : 0, untouchedOceanValid ? 1 : 0, drawdownValid ? 1 : 0,
                     selectionReprojectionValid ? 1 : 0, staleActiveReading.depthBelowSurfaceMeters,
                     reprojectedActive.reading.occupied ? 1 : 0, reprojectedActive.reading.temperatureKelvin,
                     interiorFlowSelection ? interiorFlowSelection->depthMeters : -1.0,
                     interiorFlowReading.depthBelowSurfaceMeters, stalePartialReading.occupied ? 1 : 0,
                     reprojectedPartial.reading.occupied ? 1 : 0, reprojectedFull.reading.occupied ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
