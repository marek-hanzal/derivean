#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "device/fn/DisplayOutputMetadata.hpp"
#include "device/fn/FramePacingPolicyMetadata.hpp"
#include "mcp/fn/PlanetViewTools.hpp"
#include "mcp/fn/SelectPlanetSite.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/constant/PlanetLayers.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "temporal-super-resolution/fn/TemporalResolutionModeMetadata.hpp"

#include "planet/service/PlanetControl.hpp"
#include <cmath>
#include <nlohmann/json.hpp>

namespace derivean::application {

PlanetControl::Result editPlanetView(PlanetControl& planet, const nlohmann::json& arguments,
                                     const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot) {
    if (!snapshot) {
        return std::unexpected("No planet available.");
    }
    if (arguments.empty()) {
        return std::unexpected("Specify at least one view property to update.");
    }
    auto next = planet.view();
    bool sphericalAnglesUpdated = false;
    if (arguments.contains("longitudeRadians")) {
        next.longitudeRadians = arguments.at("longitudeRadians").get<double>();
        sphericalAnglesUpdated = true;
    }
    if (arguments.contains("latitudeRadians")) {
        next.latitudeRadians = arguments.at("latitudeRadians").get<double>();
        sphericalAnglesUpdated = true;
    }
    if (sphericalAnglesUpdated) {
        next = engine::planetView::setViewSphericalAngles(next, next.longitudeRadians, next.latitudeRadians);
    }
    if (arguments.contains("zoom")) {
        const double zoom = arguments.at("zoom").get<double>();
        if (!(zoom > 0.0) || !std::isfinite(zoom) || zoom > engine::camera::maximumOrbitalZoom) {
            return std::unexpected("Zoom must be finite, positive, and within the orbital zoom limit.");
        }
        next.zoom = zoom;
    }
    if (arguments.contains("flatMap")) {
        next.flatMap = arguments.at("flatMap").get<bool>();
    }
    if (arguments.contains("flatZoom")) {
        const double flatZoom = arguments.at("flatZoom").get<double>();
        if (!std::isfinite(flatZoom) || flatZoom < 1.0 ||
            flatZoom > static_cast<double>(engine::camera::maximumOrbitalFlatZoom)) {
            return std::unexpected("Flat zoom must be finite and within [1, 1024].");
        }
        next.flatZoom = flatZoom;
    }
    if (arguments.contains("flatCenterLongitudeRadians")) {
        next.flatCenterLongitudeRadians = arguments.at("flatCenterLongitudeRadians").get<double>();
    }
    if (arguments.contains("flatCenterLatitudeRadians")) {
        next.flatCenterLatitudeRadians = arguments.at("flatCenterLatitudeRadians").get<double>();
    }
    if (arguments.contains("showGrid")) {
        next.showGrid = arguments.at("showGrid").get<bool>();
    }
    if (arguments.contains("showContours")) {
        next.showContours = arguments.at("showContours").get<bool>();
    }
    if (arguments.contains("daylight")) {
        next.daylight = arguments.at("daylight").get<bool>();
    }
    if (arguments.contains("layer")) {
        const auto& name = arguments.at("layer").get_ref<const std::string&>();
        if (const auto parsedLayer = findPlanetLayerByKey(name); parsedLayer) {
            next.layer = *parsedLayer;
        }
    }
    if (arguments.contains("vectorOverlay")) {
        const auto& name = arguments.at("vectorOverlay").get_ref<const std::string&>();
        if (const auto parsedOverlay = findPlanetVectorOverlayByKey(name); parsedOverlay) {
            next.vectorOverlay = *parsedOverlay;
        }
    }
    std::shared_ptr<const engine::surfaceExplorer::AuthoritativeCrustalReliefData> cachedRelief;
    if (arguments.contains("positionMeters") || arguments.contains("screen") || arguments.contains("depthMeters")) {
        cachedRelief =
            engine::surfaceExplorer::acquireAuthoritativeCrustalReliefData(*snapshot, planet.interactiveWorkQueue());
    }
    const engine::surfaceExplorer::SurfaceRelief* const liveSurfaceRelief =
        planet.surfaceActive() ? planet.surfaceState().relief.get() : nullptr;
    if (arguments.contains("positionMeters") || arguments.contains("screen")) {
        auto selected = detail::selectSite(planet, *snapshot, next, arguments, liveSurfaceRelief);
        if (!selected) {
            return std::unexpected(std::move(selected.error()));
        }
        if (liveSurfaceRelief != nullptr && selected->followsSurfaceDepth) {
            if (auto reprojected = engine::planetView::selectAtDepth(*snapshot, *selected, selected->depthMeters, true,
                                                                     liveSurfaceRelief);
                reprojected) {
                *selected = *reprojected;
            }
        }
        next.selection = *selected;
    }
    if (arguments.contains("depthMeters")) {
        if (!next.selection) {
            return std::unexpected("Select a site before setting depthMeters.");
        }
        auto deep = engine::planetView::selectAtDepth(
            *snapshot, *next.selection, arguments.at("depthMeters").get<double>(), true, liveSurfaceRelief);
        if (!deep) {
            return std::unexpected(std::move(deep.error()));
        }
        next.selection = *deep;
    }
    if (arguments.contains("inspectorVisible")) {
        planet.showInspector(arguments.at("inspectorVisible").get<bool>());
    }
    if (arguments.contains("performanceOverlayVisible")) {
        planet.setPerformanceOverlayVisible(arguments.at("performanceOverlayVisible").get<bool>());
    }
    if (arguments.contains("clayGeometryMode")) {
        planet.setClayGeometryMode(arguments.at("clayGeometryMode").get<bool>());
    }
    if (arguments.contains("temporalResolutionMode")) {
        const auto parsedMode = render::temporalSuperResolution::parseTemporalResolutionMode(
            arguments.at("temporalResolutionMode").get_ref<const std::string&>());
        if (!parsedMode) {
            return std::unexpected("Unknown temporalResolutionMode; expected native, fixed, auto60, or auto120.");
        }
        planet.setTemporalResolutionMode(*parsedMode);
    }
    if (arguments.contains("temporalFixedRenderScale")) {
        const double requestedScale = arguments.at("temporalFixedRenderScale").get<double>();
        if (!std::isfinite(requestedScale) ||
            requestedScale < static_cast<double>(render::temporalSuperResolution::minimumTemporalRenderScale) ||
            requestedScale > static_cast<double>(render::temporalSuperResolution::maximumTemporalRenderScale)) {
            return std::unexpected("temporalFixedRenderScale must be finite and within [0.60, 1.00].");
        }
        planet.setTemporalFixedRenderScale(static_cast<float>(requestedScale));
    }
    if (arguments.contains("framePacingPolicy")) {
        const auto parsedPolicy =
            render::device::parseFramePacingPolicy(arguments.at("framePacingPolicy").get_ref<const std::string&>());
        if (!parsedPolicy) {
            return std::unexpected("Unknown framePacingPolicy; expected adaptive, cap60, cap120, or quietLaptop.");
        }
        planet.setFramePacingPolicy(*parsedPolicy);
    }
    if (arguments.contains("quietLaptopMode")) {
        const auto parsedSetting =
            render::device::parseQuietLaptopModeSetting(arguments.at("quietLaptopMode").get_ref<const std::string&>());
        if (!parsedSetting) {
            return std::unexpected("Unknown quietLaptopMode; expected auto, on, or off.");
        }
        planet.setQuietLaptopModeSetting(*parsedSetting);
    }
    if (arguments.contains("hdrDisplayOutput")) {
        const auto parsedPreference = render::device::parseHighDynamicRangePreference(
            arguments.at("hdrDisplayOutput").get_ref<const std::string&>());
        if (!parsedPreference) {
            return std::unexpected("Unknown hdrDisplayOutput; expected auto or off.");
        }
        planet.setHighDynamicRangePreference(*parsedPreference);
    }
    if (arguments.contains("audioEnabled")) {
        planet.setAudioEnabled(arguments.at("audioEnabled").get<bool>());
    }
    return planet.applyView(next);
}

} // namespace derivean::application
