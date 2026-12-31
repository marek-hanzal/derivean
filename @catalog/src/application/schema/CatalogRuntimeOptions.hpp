#pragma once

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>

namespace derivean::catalog {

struct CatalogRuntimeOptions {
    std::optional<std::filesystem::path> renderAllOutputDirectory{};
    std::optional<std::string> singleSpecimenIdentifier{};
    std::optional<float> cameraDistanceOverrideMeters{};
    std::optional<float> cameraAzimuthOverrideDegrees{};
    std::optional<float> cameraElevationOverrideDegrees{};
    std::optional<float> cameraTargetHeightOverrideMeters{};
    bool hideUserInterface = false;
    bool benchmarkHotReload = false;
    bool clayGeometryMode = false;
    std::uint32_t viewportWidthPixels = 1440U;
    std::uint32_t viewportHeightPixels = 900U;
    std::uint32_t benchmarkFramesPerSpecimen = 12U;
};

} // namespace derivean::catalog
