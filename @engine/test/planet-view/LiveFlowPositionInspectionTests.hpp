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
#include <glm/geometric.hpp>
#include <memory>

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

    auto makeHalfNonWaterFlow = [&]() {
        auto patch = std::make_shared<LocalSurfaceFlowSnapshot>();
        patch->fluidKind = SurfaceFlowFluidKind::Magma;
        patch->centerDirectionUnit = centerUnit;
        patch->eastAxisUnit = eastAxisUnit;
        patch->southAxisUnit = southAxisUnit;
        patch->planetRadiusMeters = radiusMeters;
        patch->cellSpacingMeters = 2.0;
        patch->halfExtentMeters = 128.0;
        patch->edgeBlendMarginMeters = 30.0;
        patch->minimumNormalDot = std::cos(192.0 / radiusMeters);
        patch->gridSideCells = 128U;
        patch->patchRevision = 1U;
        patch->hasActiveMobileFlow = true;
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

    const SurfaceRelief liveNonWaterRelief{
        .localFlow = makeHalfNonWaterFlow(),
        .sourceRunIdentity = snapshot.runIdentity,
        .sourceMatterRevision = snapshot.revision(),
        .baseRevision = 1U,
        .revision = 1U,
    };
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
    auto drawdownPatch = std::make_shared<LocalSurfaceFlowSnapshot>();
    drawdownPatch->fluidKind = SurfaceFlowFluidKind::Water;
    drawdownPatch->centerDirectionUnit = centerUnit;
    drawdownPatch->eastAxisUnit = eastAxisUnit;
    drawdownPatch->southAxisUnit = southAxisUnit;
    drawdownPatch->planetRadiusMeters = radiusMeters;
    drawdownPatch->cellSpacingMeters = 2.0;
    drawdownPatch->halfExtentMeters = 24.0;
    drawdownPatch->edgeBlendMarginMeters = 2.0;
    drawdownPatch->minimumNormalDot = std::cos(48.0 / radiusMeters);
    drawdownPatch->gridSideCells = 24U;
    drawdownPatch->patchRevision = 2U;
    drawdownPatch->hasActiveMobileFlow = true;
    drawdownPatch->carriesObstacleAwareWaves = true;
    constexpr std::size_t drawdownCells = 24U * 24U;
    drawdownPatch->surfaceElevationMeters.assign(drawdownCells, baseOceanDatum.elevationMeters - 5'000.0);
    drawdownPatch->temperatureKelvin.assign(drawdownCells, 286.0f);
    drawdownPatch->bulkTemperatureKelvin.assign(drawdownCells, 286.0f);
    drawdownPatch->liquidMassFraction.assign(drawdownCells, 0.0f);
    drawdownPatch->mobileDepthMeters.assign(drawdownCells, 0.0f);
    drawdownPatch->accretedBedThicknessMeters.assign(drawdownCells, 0.0f);
    drawdownPatch->matteAlbedoRgb.assign(drawdownCells, glm::vec3{0.25f, 0.22f, 0.18f});
    drawdownPatch->initialWaterMask.assign(drawdownCells, 1U);
    drawdownPatch->waveExposureFraction.assign(drawdownCells, 0.0f);
    drawdownPatch->breakingFoamFraction.assign(drawdownCells, 0.0f);
    const SurfaceRelief liveDrawdownRelief{
        .localFlow = drawdownPatch,
        .sourceRunIdentity = snapshot.runIdentity,
        .sourceMatterRevision = snapshot.revision(),
        .baseRevision = 1U,
        .revision = 2U,
    };
    const auto drawdownDatum = sampleAuthoritativeSurfaceDatum(snapshot, oceanDirection, true, &liveDrawdownRelief);
    const core::Vector3Double drawdownContact =
        core::scaleVector(oceanDirection, drawdownDatum.surfaceRadiusMeters * (1.0 - 1.0e-12));
    const auto drawdownReading =
        planetView::inspectPosition(snapshot, drawdownContact, true, nullptr, &liveDrawdownRelief);
    const bool drawdownValid = drawdownReading.occupied && drawdownReading.surfaceAttribution.has_value() &&
                               drawdownDatum.elevationMeters < baseOceanDatum.elevationMeters - 100.0 &&
                               drawdownReading.surfaceAttribution->waterDepthMeters == 0.0 &&
                               drawdownReading.surfaceAttribution->surfaceIceFraction == 0.0;

    if (!activeNonWaterValid || !untouchedOceanValid || !drawdownValid) {
        std::fprintf(
            stderr,
            "[FAIL] LiveFlowPositionInspection: active=%d(dElev=%.2f T=%.1f liq=%.2f wDepth=%.2f) "
            "untouched=%d(dElev=%.2e T=%.1f vs %.1f wDepth=%.1f) drawdown=%d(dElev=%.1f wDepth=%.2f)\n",
            activeNonWaterValid ? 1 : 0, liveActiveDatum.elevationMeters - baseActiveDatum.elevationMeters,
            liveActiveReading.temperatureKelvin, liveActiveReading.liquidMassFraction,
            liveActiveReading.surfaceAttribution ? liveActiveReading.surfaceAttribution->waterDepthMeters : -1.0,
            untouchedOceanValid ? 1 : 0, liveUntouchedDatum.elevationMeters - baseUntouchedDatum.elevationMeters,
            liveUntouchedReading.temperatureKelvin, staticUntouchedReading.temperatureKelvin,
            liveUntouchedReading.surfaceAttribution ? liveUntouchedReading.surfaceAttribution->waterDepthMeters : -1.0,
            drawdownValid ? 1 : 0, drawdownDatum.elevationMeters - baseOceanDatum.elevationMeters,
            drawdownReading.surfaceAttribution ? drawdownReading.surfaceAttribution->waterDepthMeters : -1.0);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
