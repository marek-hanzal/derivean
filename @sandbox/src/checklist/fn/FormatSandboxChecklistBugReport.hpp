#pragma once

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "device/fn/DisplayOutputMetadata.hpp"
#include "device/schema/SwapchainColorSpaceConfiguration.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "scene/schema/SandboxEclipseMode.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"
#include "scene/service/SandboxWorldController.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"

#include <cmath>
#include <filesystem>
#include <format>
#include <string>
#include <string_view>

namespace derivean::sandbox {

// Formats a copy-ready repro report placed on the clipboard whenever a Checklist item is marked [✗ BUG].
[[nodiscard]] inline std::string formatSandboxChecklistBugReport(
    std::size_t itemIndex, std::size_t variantIndex, const SandboxWorldController& world,
    const render::device::SwapchainColorSpaceConfiguration& displayColorSpace,
    const std::filesystem::path& screenshotPath) {
    const SandboxChecklistItemDescriptor& item = lookupSandboxChecklistItem(itemIndex);
    const std::string_view variantIdentifier =
        variantIndex < item.variants.size() ? item.variants[variantIndex].identifier : std::string_view{"default"};

    const glm::dvec3 direction =
        engine::surfaceExplorer::surfaceExplorerDirection(world.explorer(), world.planetRadiusMeters());
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
    const auto& explorer = world.explorer();
    const auto& configuration = world.configuration();

    return std::format(
        "[DeRivean @sandbox Checklist BUG]\n"
        "Checklist: {} ({})\n"
        "Variant: {}\n"
        "Island: {}\n"
        "Seed: {} | Refinements: L{}\n"
        "Coordinates: {:.5f} deg {}, {:.5f} deg {}\n"
        "Camera: {} | Alt {:.2f} m | Ground {:.2f} m | Yaw {:.4f} rad | Pitch {:.4f} rad\n"
        "Environment: Lighting={} (Sun {:.1f} deg) | Weather={} | Fog {:.2f}x | Eclipse={} | Clay={} | Flashlight={}\n"
        "Display: {} (Pref {}, Headroom {:.2f}x, Peak {:.0f} nits)\n"
        "Screenshot: {}\n"
        "Repro CLI: .out/sandbox/derivean-sandbox --checklist {} --seed {} --refinements {}",
        item.identifier, item.displayName, variantIdentifier, world.activeSceneDescriptor().identifier,
        configuration.seed, configuration.surfaceRefinements, std::abs(geographic.latitudeDegrees),
        geographic.latitudeDegrees >= 0.0 ? "N" : "S", std::abs(geographic.longitudeDegrees),
        geographic.longitudeDegrees >= 0.0 ? "E" : "W", explorer.flying ? "FLY" : "WALK", explorer.altitudeMeters,
        world.groundElevationMeters(), explorer.yawRadians, explorer.pitchRadians,
        sandboxLightingPresetIdentifier(world.activeLightingPreset()), world.solarElevationDegrees(),
        sandboxWeatherPresetIdentifier(world.activeWeatherPreset()), world.volumetricFogDensityMultiplier(),
        sandboxEclipseModeIdentifier(world.activeEclipseMode()), world.clayGeometryMode() ? "on" : "off",
        render::world::surfaceFlashlightModeIdentifier(world.flashlightMode()),
        render::device::displayOutputModeShortBadge(displayColorSpace.activeOutputMode),
        render::device::highDynamicRangePreferenceIdentifier(displayColorSpace.preference),
        displayColorSpace.displayHdrHeadroom, displayColorSpace.displayPeakLuminanceNits, screenshotPath.string(),
        item.identifier, configuration.seed, configuration.surfaceRefinements);
}

} // namespace derivean::sandbox
