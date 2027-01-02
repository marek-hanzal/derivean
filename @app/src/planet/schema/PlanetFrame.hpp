#pragma once

#include "device/schema/DisplayOutputMode.hpp"
#include "device/schema/FramePacingPolicy.hpp"
#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-run/schema/SurfaceLandingAvailability.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/schema/PlanetSurfaceFrame.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"
#include "terrain-archetypes/schema/PlanetArchetypeCatalog.hpp"
#include "world/schema/PlanetAtmosphericRenderingState.hpp"

#include <SDL3/SDL_rect.h>
#include <memory>
#include <optional>

namespace derivean::application {

// Immutable frame handoff between PlanetControl and DrawDesktop / DiagnosticHud.
struct PlanetFrame {
    engine::planetRun::Status status;
    engine::planetView::View view;
    std::optional<engine::planetView::Reading> selection;
    SDL_Rect viewport{};
    float pixelDensity = 1.0f;
    double aspectRatio = 1.6;
    bool inspectorVisible = false;
    bool performanceOverlayVisible = false;
    bool clayGeometryMode = false;
    bool fastGenerationMode = true;
    render::temporalSuperResolution::TemporalResolutionMode temporalResolutionMode =
        render::temporalSuperResolution::TemporalResolutionMode::Auto60FramesPerSecond;
    float temporalFixedRenderScale = render::temporalSuperResolution::defaultFixedTemporalRenderScale;
    render::device::FramePacingPolicy framePacingPolicy = render::device::FramePacingPolicy::AdaptiveDisplayRefresh;
    render::device::QuietLaptopModeSetting quietLaptopModeSetting = render::device::QuietLaptopModeSetting::Automatic;
    render::device::HighDynamicRangePreference highDynamicRangePreference =
        render::device::HighDynamicRangePreference::Automatic;
    engine::planetRun::SurfaceLandingAvailability surfaceLanding{};
    std::shared_ptr<const render::world::PlanetSurfaceMap> surfaceMap;
    std::shared_ptr<const engine::planetPointOfInterest::PlanetPointOfInterestCatalog> pointOfInterestCatalog;
    std::shared_ptr<const engine::terrainArchetypes::PlanetArchetypeCatalog> archetypeCatalog;
    engine::surfaceBolides::ExactBolideTimestamp effectivePhysicalTimestamp{};
    std::optional<engine::surfaceBolides::UpcomingBolideForecast> upcomingBolide{};
    render::world::SpaceSkyLayout spaceSky{};
    render::world::PlanetAtmosphericRenderingState surfaceAtmosphericRendering{};
    PlanetSurfaceFrame surface{};
};

} // namespace derivean::application
