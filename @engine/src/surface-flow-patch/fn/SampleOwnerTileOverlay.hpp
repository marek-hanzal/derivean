#pragma once

#include "surface-flow-patch/fn/EvaluateLocalFlowMatteAlbedo.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

struct OwnerTileReadView {
    const LocalSurfaceFlowPatch* hotPatch = nullptr;
    const ArchivedSurfaceFlowTileState* archivedState = nullptr;
};

struct SampledCellOverlay {
    double surfaceElevationMeters = 0.0;
    float temperatureKelvin = 0.0f;
    float bulkTemperatureKelvin = 0.0f;
    float liquidMassFraction = 0.0f;
    float mobileDepthMeters = 0.0f;
    float accretedBedThicknessMeters = 0.0f;
    glm::vec3 matteAlbedoRgb{0.0f};
    std::uint8_t initialWaterMask = 0U;
};

[[nodiscard]] inline double resolveEffectiveMagmaBulkTemperatureKelvin(double currentBulkKelvin,
                                                                       double initialBulkKelvin,
                                                                       double initialSkinKelvin) noexcept {
    if (initialBulkKelvin > 0.0 && initialSkinKelvin > 0.0) {
        if (currentBulkKelvin > initialBulkKelvin) {
            return initialSkinKelvin + (currentBulkKelvin - initialBulkKelvin);
        }
        return std::min(currentBulkKelvin, initialSkinKelvin);
    }
    return initialSkinKelvin > 0.0 ? std::min(currentBulkKelvin, initialSkinKelvin) : currentBulkKelvin;
}

[[nodiscard]] inline SampledCellOverlay buildCellOverlay(double elevation, double initialSkinTemperature,
                                                         double currentSkinTemperature, double effectiveBulkTemperature,
                                                         double liquidFraction, double mobileDepth,
                                                         double accretedThickness,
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

[[nodiscard]] inline SampledCellOverlay readOwnerCellOverlay(const OwnerTileReadView& view,
                                                             std::size_t cellIndex) noexcept {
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
            const WaterCellSurfaceOverlay waterOverlay =
                evaluateWaterFlowCellSurfaceOverlay(cell.bedElevationMeters, cell.mobileDepthMeters, submergedAbyssal,
                                                    initialSkin, initialBulk, cell.temperatureKelvin, baseAlbedo);
            const bool isWetWaterCell = cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters;
            return SampledCellOverlay{
                .surfaceElevationMeters = waterOverlay.surfaceElevationMeters,
                .temperatureKelvin = static_cast<float>(waterOverlay.skinTemperatureKelvin),
                .bulkTemperatureKelvin =
                    static_cast<float>(isWetWaterCell ? cell.temperatureKelvin : waterOverlay.skinTemperatureKelvin),
                .liquidMassFraction = isWetWaterCell ? static_cast<float>(cell.liquidMassFraction) : 0.0f,
                .mobileDepthMeters = static_cast<float>(cell.mobileDepthMeters),
                .accretedBedThicknessMeters = 0.0f,
                .matteAlbedoRgb = waterOverlay.matteAlbedoRgb,
                .initialWaterMask = static_cast<std::uint8_t>((initialBulk > 0.0 || submergedAbyssal > 0.0) ? 1U : 0U),
            };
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
        const WaterCellSurfaceOverlay waterOverlay = evaluateWaterFlowCellSurfaceOverlay(
            archived.cellBedElevationsMeters[cellIndex], archived.cellMobileDepthsMeters[cellIndex], submergedAbyssal,
            initialSkin, initialBulk, archived.cellTemperaturesKelvin[cellIndex], baseAlbedo);
        const bool isWetWaterCell =
            archived.cellMobileDepthsMeters[cellIndex] > simulation::surfaceFlow::defaultWettingThresholdMeters;
        return SampledCellOverlay{
            .surfaceElevationMeters = waterOverlay.surfaceElevationMeters,
            .temperatureKelvin = static_cast<float>(waterOverlay.skinTemperatureKelvin),
            .bulkTemperatureKelvin = static_cast<float>(isWetWaterCell ? archived.cellTemperaturesKelvin[cellIndex]
                                                                       : waterOverlay.skinTemperatureKelvin),
            .liquidMassFraction =
                isWetWaterCell ? static_cast<float>(archived.cellLiquidMassFractions[cellIndex]) : 0.0f,
            .mobileDepthMeters = static_cast<float>(archived.cellMobileDepthsMeters[cellIndex]),
            .accretedBedThicknessMeters = 0.0f,
            .matteAlbedoRgb = waterOverlay.matteAlbedoRgb,
            .initialWaterMask = static_cast<std::uint8_t>((initialBulk > 0.0 || submergedAbyssal > 0.0) ? 1U : 0U),
        };
    }
    const double effectiveBulk =
        resolveEffectiveMagmaBulkTemperatureKelvin(archived.cellTemperaturesKelvin[cellIndex], 0.0, initialSkin);
    return buildCellOverlay(archived.cellBedElevationsMeters[cellIndex] + archived.cellMobileDepthsMeters[cellIndex],
                            initialSkin, skin, effectiveBulk, archived.cellLiquidMassFractions[cellIndex],
                            archived.cellMobileDepthsMeters[cellIndex],
                            archived.cellAccretedBedThicknessesMeters[cellIndex], baseAlbedo);
}

template <typename CellType, typename MemberPointer>
[[nodiscard]] inline double blendFourCornerOverlayMember(const CellType& northWest, const CellType& northEast,
                                                         const CellType& southWest, const CellType& southEast,
                                                         double weightEast, double weightSouth,
                                                         MemberPointer member) noexcept {
    const double weightNorthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightNorthEast = weightEast * (1.0 - weightSouth);
    const double weightSouthWest = (1.0 - weightEast) * weightSouth;
    const double weightSouthEast = weightEast * weightSouth;
    return weightNorthWest * static_cast<double>(northWest.*member) +
           weightNorthEast * static_cast<double>(northEast.*member) +
           weightSouthWest * static_cast<double>(southWest.*member) +
           weightSouthEast * static_cast<double>(southEast.*member);
}

[[nodiscard]] inline SampledCellOverlay sampleOwnerTileBilinear(const OwnerTileReadView& view,
                                                                double horizontalFraction,
                                                                double verticalFraction) noexcept {
    const std::uint32_t side =
        view.hotPatch != nullptr ? view.hotPatch->gridSideCells : view.archivedState->gridSideCells;
    const double sideDouble = static_cast<double>(side);
    const double continuousColumn = std::clamp(horizontalFraction * sideDouble - 0.5, 0.0, sideDouble - 1.0);
    const double continuousRow = std::clamp(verticalFraction * sideDouble - 0.5, 0.0, sideDouble - 1.0);
    const std::size_t firstColumn = static_cast<std::size_t>(continuousColumn);
    const std::size_t firstRow = static_cast<std::size_t>(continuousRow);
    const std::size_t secondColumn = std::min(firstColumn + 1U, static_cast<std::size_t>(side - 1U));
    const std::size_t secondRow = std::min(firstRow + 1U, static_cast<std::size_t>(side - 1U));
    const double weightEast = continuousColumn - static_cast<double>(firstColumn);
    const double weightSouth = continuousRow - static_cast<double>(firstRow);

    const std::size_t stride = side;
    const SampledCellOverlay northWest = readOwnerCellOverlay(view, firstRow * stride + firstColumn);
    if (weightEast == 0.0 && weightSouth == 0.0) {
        return northWest;
    }
    const SampledCellOverlay northEast = readOwnerCellOverlay(view, firstRow * stride + secondColumn);
    const SampledCellOverlay southWest = readOwnerCellOverlay(view, secondRow * stride + firstColumn);
    const SampledCellOverlay southEast = readOwnerCellOverlay(view, secondRow * stride + secondColumn);

    const double weightNorthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightNorthEast = weightEast * (1.0 - weightSouth);
    const double weightSouthWest = (1.0 - weightEast) * weightSouth;
    const double weightSouthEast = weightEast * weightSouth;
    return SampledCellOverlay{
        .surfaceElevationMeters =
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &SampledCellOverlay::surfaceElevationMeters),
        .temperatureKelvin =
            static_cast<float>(blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast,
                                                            weightSouth, &SampledCellOverlay::temperatureKelvin)),
        .bulkTemperatureKelvin =
            static_cast<float>(blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast,
                                                            weightSouth, &SampledCellOverlay::bulkTemperatureKelvin)),
        .liquidMassFraction =
            static_cast<float>(blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast,
                                                            weightSouth, &SampledCellOverlay::liquidMassFraction)),
        .mobileDepthMeters =
            static_cast<float>(blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast,
                                                            weightSouth, &SampledCellOverlay::mobileDepthMeters)),
        .accretedBedThicknessMeters = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &SampledCellOverlay::accretedBedThicknessMeters)),
        .matteAlbedoRgb = static_cast<float>(weightNorthWest) * northWest.matteAlbedoRgb +
                          static_cast<float>(weightNorthEast) * northEast.matteAlbedoRgb +
                          static_cast<float>(weightSouthWest) * southWest.matteAlbedoRgb +
                          static_cast<float>(weightSouthEast) * southEast.matteAlbedoRgb,
        .initialWaterMask = static_cast<std::uint8_t>(northWest.initialWaterMask | northEast.initialWaterMask |
                                                      southWest.initialWaterMask | southEast.initialWaterMask),
    };
}

} // namespace derivean::engine::surfaceFlowPatch
