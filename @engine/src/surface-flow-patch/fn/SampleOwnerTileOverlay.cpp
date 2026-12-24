#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"

#include "surface-flow-patch/fn/EvaluateLocalFlowMatteAlbedo.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <cstddef>
#include <span>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double resolveEffectiveMagmaBulkTemperatureKelvin(double currentBulkKelvin, double initialBulkKelvin,
                                                                double initialSkinKelvin) noexcept {
    if (initialBulkKelvin > 0.0 && initialSkinKelvin > 0.0) {
        if (currentBulkKelvin > initialBulkKelvin) {
            return initialSkinKelvin + (currentBulkKelvin - initialBulkKelvin);
        }
        return std::min(currentBulkKelvin, initialSkinKelvin);
    }
    return initialSkinKelvin > 0.0 ? std::min(currentBulkKelvin, initialSkinKelvin) : currentBulkKelvin;
}

[[nodiscard]] SampledCellOverlay buildCellOverlay(double elevation, double initialSkinTemperature,
                                                  double currentSkinTemperature, double effectiveBulkTemperature,
                                                  double liquidFraction, double mobileDepth, double accretedThickness,
                                                  glm::vec3 baseMatteAlbedoRgb) noexcept {
    return SampledCellOverlay{
        .surfaceElevationMeters = elevation,
        .temperatureKelvin = static_cast<float>(currentSkinTemperature),
        .bulkTemperatureKelvin = static_cast<float>(effectiveBulkTemperature),
        .liquidMassFraction = static_cast<float>(liquidFraction),
        .mobileDepthMeters = static_cast<float>(mobileDepth),
        .accretedBedThicknessMeters = static_cast<float>(accretedThickness),
        .matteAlbedoRgb = evaluateLocalFlowCellMatteAlbedoRgb(baseMatteAlbedoRgb, initialSkinTemperature,
                                                              currentSkinTemperature, mobileDepth, accretedThickness),
    };
}

[[nodiscard]] SampledCellOverlay buildWaterCellOverlay(
    double bedElevationMeters, double mobileDepthMeters, double submergedAbyssalDepthMeters,
    double initialSkinTemperatureKelvin, double initialBulkTemperatureKelvin, double bulkTemperatureKelvin,
    double liquidMassFraction, double gravityMetersPerSecondSquared, double cellSpacingMeters,
    std::uint32_t gridSideCells, std::size_t cellIndex, std::span<const double> internalDischarges,
    float breakingFoamFraction, glm::vec3 baseMatteAlbedoRgb) noexcept {
    const WaterCellSurfaceOverlay waterOverlay = evaluateWaterFlowCellSurfaceOverlay(
        bedElevationMeters, mobileDepthMeters, submergedAbyssalDepthMeters, initialSkinTemperatureKelvin,
        initialBulkTemperatureKelvin, bulkTemperatureKelvin, baseMatteAlbedoRgb);
    const bool isWetWaterCell = mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters;
    const std::uint32_t row = gridSideCells > 0U ? static_cast<std::uint32_t>(cellIndex / gridSideCells) : 0U;
    const std::uint32_t column = gridSideCells > 0U ? static_cast<std::uint32_t>(cellIndex % gridSideCells) : 0U;
    const ReconstructedCellVelocityAndConvergence velocitySample =
        isWetWaterCell ? reconstructCellCenterVelocityAndConvergence(mobileDepthMeters, gravityMetersPerSecondSquared,
                                                                     internalDischarges, gridSideCells,
                                                                     cellSpacingMeters, row, column)
                       : ReconstructedCellVelocityAndConvergence{};
    return SampledCellOverlay{
        .surfaceElevationMeters = waterOverlay.surfaceElevationMeters,
        .temperatureKelvin = static_cast<float>(waterOverlay.skinTemperatureKelvin),
        .bulkTemperatureKelvin =
            static_cast<float>(isWetWaterCell ? bulkTemperatureKelvin : waterOverlay.skinTemperatureKelvin),
        .liquidMassFraction = isWetWaterCell ? static_cast<float>(liquidMassFraction) : 0.0f,
        .mobileDepthMeters = static_cast<float>(mobileDepthMeters),
        .accretedBedThicknessMeters = 0.0f,
        .breakingFoamFraction = isWetWaterCell ? std::clamp(breakingFoamFraction, 0.0f, 1.0f) : 0.0f,
        .surfaceVelocityEastMetersPerSecond = velocitySample.velocityEastMetersPerSecond,
        .surfaceVelocitySouthMetersPerSecond = velocitySample.velocitySouthMetersPerSecond,
        .matteAlbedoRgb = waterOverlay.matteAlbedoRgb,
        .initialWaterMask = static_cast<std::uint8_t>(
            (initialBulkTemperatureKelvin > 0.0 || submergedAbyssalDepthMeters > 0.0) ? 1U : 0U),
    };
}

} // namespace

bool ownerViewHasPersistentBreakingFoam(const OwnerTileReadView& view) noexcept {
    const auto hasAnyPositiveFoam = [](const std::vector<float>& foam) noexcept {
        return std::ranges::any_of(foam, [](float value) noexcept {
            return value > 0.0f;
        });
    };
    if (view.hotPatch != nullptr) {
        const auto& patch = *view.hotPatch;
        return patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water &&
               patch.cellBreakingFoamFraction.size() == patch.state.cells.size() &&
               (patch.completedCanonicalSubsteps > 0U || hasAnyPositiveFoam(patch.cellBreakingFoamFraction));
    }
    if (view.archivedState != nullptr) {
        const auto& archived = *view.archivedState;
        return archived.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water &&
               archived.cellBreakingFoamFraction.size() == archived.cellMobileDepthsMeters.size() &&
               (archived.completedCanonicalSubsteps > 0U || hasAnyPositiveFoam(archived.cellBreakingFoamFraction));
    }
    return false;
}

OwnerTangentVelocityProjectionMatrix resolveOwnerVelocityRotationIntoTarget(
    const OwnerTileReadView& view, const WorldSurfaceFlowTileKey& ownerKey, double planetRadiusMeters,
    const LocalSurfaceFlowPatch& targetPatch) noexcept {
    if (ownerKey == targetPatch.tileKey) {
        return {};
    }
    glm::dvec3 ownerEastAxisUnit = targetPatch.eastAxisUnit;
    glm::dvec3 ownerSouthAxisUnit = targetPatch.southAxisUnit;
    if (view.hotPatch != nullptr) {
        ownerEastAxisUnit = view.hotPatch->eastAxisUnit;
        ownerSouthAxisUnit = view.hotPatch->southAxisUnit;
    } else if (view.archivedState != nullptr) {
        const glm::dvec3 ownerCenterDirection =
            computeWorldSurfaceFlowTileCenterDirection(ownerKey, planetRadiusMeters);
        buildCanonicalWorldTileTangentFrame(ownerKey, ownerCenterDirection, ownerEastAxisUnit, ownerSouthAxisUnit);
    }
    return buildOwnerTangentVelocityProjectionMatrix(ownerEastAxisUnit, ownerSouthAxisUnit, targetPatch.eastAxisUnit,
                                                     targetPatch.southAxisUnit);
}

SampledCellOverlay readOwnerCellOverlay(const OwnerTileReadView& view, std::size_t cellIndex,
                                        double fallbackGravityMetersPerSecondSquared,
                                        double fallbackCellSpacingMeters) noexcept {
    if (view.hotPatch != nullptr) {
        const auto& patch = *view.hotPatch;
        const auto& cell = patch.state.cells[cellIndex];
        const double skin = cellIndex < patch.cellSkinTemperaturesKelvin.size()
                                ? patch.cellSkinTemperaturesKelvin[cellIndex]
                                : cell.temperatureKelvin;
        const double initialSkin = cellIndex < patch.cellInitialSkinTemperaturesKelvin.size()
                                       ? static_cast<double>(patch.cellInitialSkinTemperaturesKelvin[cellIndex])
                                       : skin;
        const glm::vec3 baseAlbedo = cellIndex < patch.cellBaseMatteAlbedosRgb.size()
                                         ? patch.cellBaseMatteAlbedosRgb[cellIndex]
                                         : surfaceExplorer::defaultMatteSurfaceAlbedoRgb;
        if (patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
            const double submergedAbyssal = cellIndex < patch.cellSubmergedAbyssalDepthsMeters.size()
                                                ? patch.cellSubmergedAbyssalDepthsMeters[cellIndex]
                                                : 0.0;
            const double initialBulk = cellIndex < patch.cellInitialBulkTemperaturesKelvin.size()
                                           ? static_cast<double>(patch.cellInitialBulkTemperaturesKelvin[cellIndex])
                                           : 0.0;
            const float foamFraction =
                cellIndex < patch.cellBreakingFoamFraction.size() ? patch.cellBreakingFoamFraction[cellIndex] : 0.0f;
            return buildWaterCellOverlay(cell.bedElevationMeters, cell.mobileDepthMeters, submergedAbyssal, initialSkin,
                                         initialBulk, cell.temperatureKelvin, cell.liquidMassFraction,
                                         cell.gravityMetersPerSecondSquared, patch.cellSpacingMeters,
                                         patch.gridSideCells, cellIndex,
                                         patch.state.edgeUnitDischargesSquareMetersPerSecond, foamFraction, baseAlbedo);
        }
        const double initialBulk = cellIndex < patch.cellInitialBulkTemperaturesKelvin.size()
                                       ? static_cast<double>(patch.cellInitialBulkTemperaturesKelvin[cellIndex])
                                       : cell.temperatureKelvin;
        const double effectiveBulk =
            resolveEffectiveMagmaBulkTemperatureKelvin(cell.temperatureKelvin, initialBulk, initialSkin);
        return buildCellOverlay(cell.bedElevationMeters + cell.mobileDepthMeters, initialSkin, skin, effectiveBulk,
                                cell.liquidMassFraction, cell.mobileDepthMeters, cell.accretedBedThicknessMeters,
                                baseAlbedo);
    }
    const auto& archived = *view.archivedState;
    const double skin = cellIndex < archived.cellSkinTemperaturesKelvin.size()
                            ? archived.cellSkinTemperaturesKelvin[cellIndex]
                            : archived.cellTemperaturesKelvin[cellIndex];
    const double initialSkin = cellIndex < archived.cellInitialSkinTemperaturesKelvin.size()
                                   ? static_cast<double>(archived.cellInitialSkinTemperaturesKelvin[cellIndex])
                                   : skin;
    const glm::vec3 baseAlbedo = cellIndex < archived.cellBaseMatteAlbedosRgb.size()
                                     ? archived.cellBaseMatteAlbedosRgb[cellIndex]
                                     : surfaceExplorer::defaultMatteSurfaceAlbedoRgb;
    if (archived.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
        const double submergedAbyssal = cellIndex < archived.cellSubmergedAbyssalDepthsMeters.size()
                                            ? archived.cellSubmergedAbyssalDepthsMeters[cellIndex]
                                            : 0.0;
        const double initialBulk = cellIndex < archived.cellInitialBulkTemperaturesKelvin.size()
                                       ? static_cast<double>(archived.cellInitialBulkTemperaturesKelvin[cellIndex])
                                       : 0.0;
        const float foamFraction =
            cellIndex < archived.cellBreakingFoamFraction.size() ? archived.cellBreakingFoamFraction[cellIndex] : 0.0f;
        return buildWaterCellOverlay(archived.cellBedElevationsMeters[cellIndex],
                                     archived.cellMobileDepthsMeters[cellIndex], submergedAbyssal, initialSkin,
                                     initialBulk, archived.cellTemperaturesKelvin[cellIndex],
                                     archived.cellLiquidMassFractions[cellIndex], fallbackGravityMetersPerSecondSquared,
                                     fallbackCellSpacingMeters, archived.gridSideCells, cellIndex,
                                     archived.edgeUnitDischargesSquareMetersPerSecond, foamFraction, baseAlbedo);
    }
    const double effectiveBulk =
        resolveEffectiveMagmaBulkTemperatureKelvin(archived.cellTemperaturesKelvin[cellIndex], 0.0, initialSkin);
    return buildCellOverlay(archived.cellBedElevationsMeters[cellIndex] + archived.cellMobileDepthsMeters[cellIndex],
                            initialSkin, skin, effectiveBulk, archived.cellLiquidMassFractions[cellIndex],
                            archived.cellMobileDepthsMeters[cellIndex],
                            archived.cellAccretedBedThicknessesMeters[cellIndex], baseAlbedo);
}

} // namespace derivean::engine::surfaceFlowPatch
