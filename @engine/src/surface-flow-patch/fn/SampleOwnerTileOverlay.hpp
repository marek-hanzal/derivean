#pragma once

#include "surface-flow-patch/fn/ReconstructSurfaceFlowVelocity.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"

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
    float breakingFoamFraction = 0.0f;
    float surfaceVelocityEastMetersPerSecond = 0.0f;
    float surfaceVelocitySouthMetersPerSecond = 0.0f;
    glm::vec3 matteAlbedoRgb{0.0f};
    std::uint8_t initialWaterMask = 0U;
};

[[nodiscard]] bool ownerViewHasPersistentBreakingFoam(const OwnerTileReadView& view) noexcept;

[[nodiscard]] OwnerTangentVelocityProjectionMatrix resolveOwnerVelocityRotationIntoTarget(
    const OwnerTileReadView& view, const WorldSurfaceFlowTileKey& ownerKey, double planetRadiusMeters,
    const LocalSurfaceFlowPatch& targetPatch) noexcept;

[[nodiscard]] SampledCellOverlay readOwnerCellOverlay(const OwnerTileReadView& view, std::size_t cellIndex,
                                                      double fallbackGravityMetersPerSecondSquared = 9.80665,
                                                      double fallbackCellSpacingMeters = 2.0) noexcept;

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

template <typename CellType>
[[nodiscard]] inline SampledCellOverlay blendFourCornerCellOverlays(const CellType& northWest,
                                                                    const CellType& northEast,
                                                                    const CellType& southWest,
                                                                    const CellType& southEast, double weightEast,
                                                                    double weightSouth) noexcept {
    const double weightNorthWest = (1.0 - weightEast) * (1.0 - weightSouth);
    const double weightNorthEast = weightEast * (1.0 - weightSouth);
    const double weightSouthWest = (1.0 - weightEast) * weightSouth;
    const double weightSouthEast = weightEast * weightSouth;
    return SampledCellOverlay{
        .surfaceElevationMeters = blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast,
                                                               weightSouth, &CellType::surfaceElevationMeters),
        .temperatureKelvin = static_cast<float>(blendFourCornerOverlayMember(
            northWest, northEast, southWest, southEast, weightEast, weightSouth, &CellType::temperatureKelvin)),
        .bulkTemperatureKelvin = static_cast<float>(blendFourCornerOverlayMember(
            northWest, northEast, southWest, southEast, weightEast, weightSouth, &CellType::bulkTemperatureKelvin)),
        .liquidMassFraction = static_cast<float>(blendFourCornerOverlayMember(
            northWest, northEast, southWest, southEast, weightEast, weightSouth, &CellType::liquidMassFraction)),
        .mobileDepthMeters = static_cast<float>(blendFourCornerOverlayMember(
            northWest, northEast, southWest, southEast, weightEast, weightSouth, &CellType::mobileDepthMeters)),
        .accretedBedThicknessMeters =
            static_cast<float>(blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast,
                                                            weightSouth, &CellType::accretedBedThicknessMeters)),
        .breakingFoamFraction = static_cast<float>(blendFourCornerOverlayMember(
            northWest, northEast, southWest, southEast, weightEast, weightSouth, &CellType::breakingFoamFraction)),
        .surfaceVelocityEastMetersPerSecond = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &CellType::surfaceVelocityEastMetersPerSecond)),
        .surfaceVelocitySouthMetersPerSecond = static_cast<float>(
            blendFourCornerOverlayMember(northWest, northEast, southWest, southEast, weightEast, weightSouth,
                                         &CellType::surfaceVelocitySouthMetersPerSecond)),
        .matteAlbedoRgb = static_cast<float>(weightNorthWest) * northWest.matteAlbedoRgb +
                          static_cast<float>(weightNorthEast) * northEast.matteAlbedoRgb +
                          static_cast<float>(weightSouthWest) * southWest.matteAlbedoRgb +
                          static_cast<float>(weightSouthEast) * southEast.matteAlbedoRgb,
        .initialWaterMask = static_cast<std::uint8_t>(northWest.initialWaterMask | northEast.initialWaterMask |
                                                      southWest.initialWaterMask | southEast.initialWaterMask),
    };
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
    return blendFourCornerCellOverlays(northWest, readOwnerCellOverlay(view, firstRow * stride + secondColumn),
                                       readOwnerCellOverlay(view, secondRow * stride + firstColumn),
                                       readOwnerCellOverlay(view, secondRow * stride + secondColumn), weightEast,
                                       weightSouth);
}

} // namespace derivean::engine::surfaceFlowPatch
