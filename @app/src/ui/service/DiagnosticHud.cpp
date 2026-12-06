// Cohesive real-time RmlUi telemetry and physical inspector controller (295 lines).
#include "ui/service/DiagnosticHud.hpp"

#include "material/fn/MaterialCatalog.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <cstdio>

namespace derivean::application::ui {

namespace {

const char* formatRenderModeLabel(engine::camera::DiagnosticRenderMode renderMode) noexcept {
    switch (renderMode) {
        case engine::camera::DiagnosticRenderMode::PhysicalBlackbody:
            return "1: Physical Blackbody";
        case engine::camera::DiagnosticRenderMode::ElevationHeatmap:
            return "2: Elevation Heatmap";
        case engine::camera::DiagnosticRenderMode::TemperatureHeatmap:
            return "3: Temperature Heatmap";
        case engine::camera::DiagnosticRenderMode::FlowSpeedHeatmap:
            return "4: Flow Speed Heatmap";
        default:
            return "Unknown";
    }
}

} // namespace

DiagnosticHud::~DiagnosticHud() {
    shutdown();
}

bool DiagnosticHud::initialize(
    const render::device::GraphicsDevice& graphicsDevice,
    std::uint32_t viewportWidthPixels,
    std::uint32_t viewportHeightPixels,
    float displayDensityScale
) {
    viewportWidthPixels_ = viewportWidthPixels;
    viewportHeightPixels_ = viewportHeightPixels;

    if (!renderBackend_.initialize(graphicsDevice)) {
        return false;
    }

    Rml::SetSystemInterface(&systemBackend_);
    Rml::SetFileInterface(&fileBackend_);
    Rml::SetRenderInterface(&renderBackend_);

    if (!Rml::Initialise()) {
        std::fprintf(stderr, "[interface] Rml::Initialise failed.\n");
        return false;
    }
    interfaceLibraryInitialized_ = true;

    Rml::LoadFontFace("fonts/Inter.ttf", true);
    Rml::LoadFontFace("fonts/JetBrainsMono-Medium.ttf", false);

    context_ = Rml::CreateContext(
        "derivean-diagnostics-overlay",
        Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_))
    );
    if (context_ == nullptr) {
        shutdown();
        return false;
    }
    context_->SetDensityIndependentPixelRatio(displayDensityScale > 0.0f ? displayDensityScale : 1.0f);

    document_ = context_->LoadDocument("ui/hud.rml");
    if (document_ == nullptr) {
        std::fprintf(stderr, "[interface] Failed to load embedded ui/hud.rml.\n");
        shutdown();
        return false;
    }
    document_->Show();
    return true;
}

void DiagnosticHud::shutdown() noexcept {
    if (document_ != nullptr) {
        document_->Close();
        document_ = nullptr;
    }
    if (context_ != nullptr) {
        Rml::RemoveContext(context_->GetName());
        context_ = nullptr;
    }
    if (interfaceLibraryInitialized_) {
        Rml::Shutdown();
        interfaceLibraryInitialized_ = false;
    }
    renderBackend_.shutdown();
}

void DiagnosticHud::resizeViewport(
    std::uint32_t viewportWidthPixels,
    std::uint32_t viewportHeightPixels,
    float displayDensityScale
) {
    viewportWidthPixels_ = viewportWidthPixels;
    viewportHeightPixels_ = viewportHeightPixels;
    if (context_ != nullptr) {
        context_->SetDimensions(Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)));
        context_->SetDensityIndependentPixelRatio(displayDensityScale > 0.0f ? displayDensityScale : 1.0f);
    }
}

void DiagnosticHud::setElementText(const char* elementIdentifier, const char* textValue) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* element = document_->GetElementById(elementIdentifier)) {
        element->SetInnerRML(textValue);
    }
}

void DiagnosticHud::updateTelemetry(const engine::world::FrameDiagnosticReport& report) {
    if (document_ == nullptr) {
        return;
    }
    char formattedText[192]{};

    if (report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
        setElementText(
            "view-badge",
            report.isWalkModeEnabled
                ? "Planet Surface · Walk"
                : "Planet Surface · Fly"
        );
    } else {
        setElementText("view-badge", "Orbital Planet Globe (Click to Land)");
    }
    setElementText("render-badge", formatRenderModeLabel(report.activeRenderMode));

    std::snprintf(
        formattedText,
        sizeof(formattedText),
        "%s t = %.1f s · %.1fx",
        report.isSimulationPaused ? "[PAUSED]" : "[LIVE]",
        report.planetDiagnostics.elapsedTimeSeconds,
        report.timeScaleMultiplier
    );
    setElementText("time-badge", formattedText);

    std::snprintf(
        formattedText,
        sizeof(formattedText),
        "%.0f FPS · sim %.2f ms",
        report.frameRateFramesPerSecond,
        report.simulationStepMilliseconds
    );
    setElementText("performance-badge", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.4e kg", report.planetDiagnostics.totalMagmaMassKilograms);
    setElementText("global-mass", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%+.2e", report.planetDiagnostics.relativeMassDrift);
    setElementText("global-mass-drift", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.4e J", report.planetDiagnostics.totalThermalEnergyJoules);
    setElementText("global-thermal", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%+.2e", report.planetDiagnostics.relativeThermalEnergyDrift);
    setElementText("global-thermal-drift", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.4e J", report.planetDiagnostics.totalMechanicalEnergyJoules);
    setElementText("global-mechanical", formattedText);

    std::snprintf(
        formattedText,
        sizeof(formattedText),
        "%.1f / %.1f / %.1f m",
        report.planetDiagnostics.minimumDepthMeters,
        report.planetDiagnostics.meanDepthMeters,
        report.planetDiagnostics.maximumDepthMeters
    );
    setElementText("global-depth-range", formattedText);

    std::snprintf(
        formattedText,
        sizeof(formattedText),
        "%.0f / %.0f / %.0f K",
        report.planetDiagnostics.minimumTemperatureKelvin,
        report.planetDiagnostics.meanTemperatureKelvin,
        report.planetDiagnostics.maximumTemperatureKelvin
    );
    setElementText("global-temperature-range", formattedText);

    std::snprintf(
        formattedText,
        sizeof(formattedText),
        "%.3f m/s · %.3f",
        report.planetDiagnostics.maximumFlowSpeedMetersPerSecond,
        report.planetDiagnostics.courantFriedrichsLewyNumber
    );
    setElementText("global-flow-courant", formattedText);

    std::snprintf(
        formattedText,
        sizeof(formattedText),
        "lat %+.2f, lon %+.2f (cell %u)",
        report.landedAnchor.latitudeDegrees,
        report.landedAnchor.longitudeDegrees,
        report.landedAnchor.hostingPlanetCellIndex
    );
    setElementText("anchor-coordinates", formattedText);

    std::snprintf(
        formattedText,
        sizeof(formattedText),
        "%+.2e (Courant %.3f)",
        report.localPatchRelativeVolumeDrift,
        report.localPatchCourantNumber
    );
    setElementText("local-volume-drift", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%u quads · %.2f ms", report.renderedQuadCount, report.meshBuildMilliseconds);
    setElementText("mesh-statistics", formattedText);

    if (Rml::Element* crosshairElement = document_->GetElementById("crosshair")) {
        crosshairElement->SetProperty(
            "display",
            report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels ? "block" : "none"
        );
    }

    if (report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
        setElementText("inspector-heading", "VOXEL COLUMN INSPECTOR (CROSSHAIR)");
        const auto& sample = report.inspectedVoxelColumn;
        if (sample.hasValidHit) {
            std::snprintf(formattedText, sizeof(formattedText), "[%u, %u] (E %+.2fm, N %+.2fm)",
                          sample.columnEastIndex, sample.columnNorthIndex, sample.localEastMeters, sample.localNorthMeters);
            setElementText("inspect-location", formattedText);

            const auto properties = simulation::material::getMaterialProperties(sample.materialIdentifier);
            std::snprintf(formattedText, sizeof(formattedText), "%.*s (Molten)",
                          static_cast<int>(properties.displayName.size()), properties.displayName.data());
            setElementText("inspect-material", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "voxel %+d + %u/16 (%.2f mm)",
                          sample.integerVoxelTopIndex, sample.surfaceLayerSixteenths, sample.surfaceLayerMillimeters);
            setElementText("inspect-voxel-layer", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "%.3f m (%+.3f m)",
                          sample.magmaDepthMeters, sample.continuousSurfaceHeightMeters);
            setElementText("inspect-depth", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "%+.4f m/s", sample.depthRateMetersPerSecond);
            setElementText("inspect-depth-rate", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "%.2f K", sample.temperatureKelvin);
            setElementText("inspect-temperature", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.4f K/s", sample.temperatureRateKelvinPerSecond);
            setElementText("inspect-temperature-rate", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "%.1f kg/m^3", sample.densityKilogramsPerCubicMeter);
            setElementText("inspect-density", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.4f Pa*s", sample.viscosityPascalSeconds);
            setElementText("inspect-viscosity", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "%+.2f / %+.2f / %.2f m/s",
                          sample.flowEastMetersPerSecond, sample.flowNorthMetersPerSecond, sample.flowSpeedMetersPerSecond);
            setElementText("inspect-velocity", formattedText);
        } else {
            setElementText("inspect-location", "Aim crosshair at surface");
            setElementText("inspect-material", "-");
            setElementText("inspect-voxel-layer", "-");
            setElementText("inspect-depth", "-");
            setElementText("inspect-depth-rate", "-");
            setElementText("inspect-temperature", "-");
            setElementText("inspect-temperature-rate", "-");
            setElementText("inspect-density", "-");
            setElementText("inspect-viscosity", "-");
            setElementText("inspect-velocity", "-");
        }
    } else {
        setElementText("inspector-heading", "PLANET CELL INSPECTOR (CURSOR · CLICK TO LAND)");
        if (report.hasInspectedPlanetCell) {
            const auto& cell = report.inspectedPlanetCell;
            std::snprintf(formattedText, sizeof(formattedText), "SCVT #%u (%u-gon) · %+.1f, %+.1f deg",
                          cell.cellIndex, static_cast<unsigned int>(cell.polygonVertexCount), cell.latitudeDegrees, cell.longitudeDegrees);
            setElementText("inspect-location", formattedText);
            setElementText("inspect-material", "Silicate Magma (Global Ocean)");
            std::snprintf(formattedText, sizeof(formattedText), "area %.0f km^2", cell.cellAreaSquareMeters * 1.0e-6);
            setElementText("inspect-voxel-layer", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f m (%+.2f m)",
                          cell.magmaDepthMeters, cell.surfaceElevationOffsetMeters);
            setElementText("inspect-depth", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.3e m/s", cell.depthRateMetersPerSecond);
            setElementText("inspect-depth-rate", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f K", cell.temperatureKelvin);
            setElementText("inspect-temperature", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.3e K/s", cell.temperatureRateKelvinPerSecond);
            setElementText("inspect-temperature-rate", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.1f kg/m^3", cell.densityKilogramsPerCubicMeter);
            setElementText("inspect-density", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.4f Pa*s", cell.viscosityPascalSeconds);
            setElementText("inspect-viscosity", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.2f / %+.2f / %.2f m/s",
                          cell.flowEastMetersPerSecond, cell.flowNorthMetersPerSecond, cell.flowSpeedMetersPerSecond);
            setElementText("inspect-velocity", formattedText);
        } else {
            setElementText("inspect-location", "Hover planet globe to inspect");
        }
    }
}

void DiagnosticHud::renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture) {
    if (context_ == nullptr) {
        return;
    }
    context_->Update();
    renderBackend_.beginFrameRecording(viewportWidthPixels_, viewportHeightPixels_);
    context_->Render();
    renderBackend_.uploadAndDrawFrame(commandBuffer, colorTargetTexture);
}

} // namespace derivean::application::ui
