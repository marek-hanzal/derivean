#pragma once

#include "interface/schema/CatalogSidebarTabKind.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>

namespace derivean::catalog {

struct CatalogRuntimeOptions {
    std::optional<std::filesystem::path> renderAllOutputDirectory{};
    std::optional<std::filesystem::path> captureOutputFilePath{};
    std::optional<std::string> singleSpecimenIdentifier{};
    std::optional<float> cameraDistanceOverrideMeters{};
    std::optional<float> cameraAzimuthOverrideDegrees{};
    std::optional<float> cameraElevationOverrideDegrees{};
    std::optional<float> cameraTargetXOverrideMeters{};
    std::optional<float> cameraTargetHeightOverrideMeters{};
    std::optional<float> cameraTargetZOverrideMeters{};
    std::optional<float> sunAzimuthOverrideDegrees{};
    std::optional<float> sunElevationOverrideDegrees{};
    std::optional<std::uint32_t> matterClassOverride{};
    CatalogSidebarTabKind initialSidebarTab = CatalogSidebarTabKind::Catalogue;
    bool hideSidebarPanel = false;
    bool hideUserInterface = false;
    bool clayGeometryMode = false;
    std::optional<bool> referenceGridEnabledOverride{};
    std::uint32_t viewportWidthPixels = 1440U;
    std::uint32_t viewportHeightPixels = 900U;
    std::uint32_t benchmarkFramesPerSpecimen = 12U;
};

} // namespace derivean::catalog
