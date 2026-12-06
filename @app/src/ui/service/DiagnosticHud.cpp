// Cohesive real-time RmlUi telemetry, interactive deep-time controls, and physical inspector controller (404 lines).
#include "ui/service/DiagnosticHud.hpp"

#include "material/fn/MaterialCatalog.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

constexpr double kSecondsPerDay = 86400.0;
constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;

} // namespace

void DiagnosticHud::TimeJumpButtonListener::ProcessEvent(Rml::Event& /*event*/) {
    pendingTargetSeconds_ += jumpDurationSeconds_;
}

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
    displayDensityScale_ = (displayDensityScale > 0.0f) ? displayDensityScale : 1.0f;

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
    context_->SetDensityIndependentPixelRatio(displayDensityScale_);

    document_ = context_->LoadDocument("ui/hud.rml");
    if (document_ == nullptr) {
        std::fprintf(stderr, "[interface] Failed to load embedded ui/hud.rml.\n");
        shutdown();
        return false;
    }
    attachTimeJumpButton("jump-1d", kSecondsPerDay);
    attachTimeJumpButton("jump-10d", 10.0 * kSecondsPerDay);
    attachTimeJumpButton("jump-100d", 100.0 * kSecondsPerDay);
    attachTimeJumpButton("jump-1y", kSecondsPerJulianYear);
    attachTimeJumpButton("jump-10y", 10.0 * kSecondsPerJulianYear);
    document_->Show();
    return true;
}

void DiagnosticHud::attachTimeJumpButton(const char* elementIdentifier, double jumpDurationSeconds) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* buttonElement = document_->GetElementById(elementIdentifier)) {
        auto listener = std::make_unique<TimeJumpButtonListener>(pendingTimeJumpSeconds_, jumpDurationSeconds);
        buttonElement->AddEventListener(Rml::EventId::Click, listener.get());
        timeJumpListeners_.push_back(std::move(listener));
    }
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
    timeJumpListeners_.clear();
    renderBackend_.shutdown();
}

void DiagnosticHud::resizeViewport(
    std::uint32_t viewportWidthPixels,
    std::uint32_t viewportHeightPixels,
    float displayDensityScale
) {
    viewportWidthPixels_ = viewportWidthPixels;
    viewportHeightPixels_ = viewportHeightPixels;
    displayDensityScale_ = (displayDensityScale > 0.0f) ? displayDensityScale : 1.0f;
    if (context_ != nullptr) {
        context_->SetDimensions(Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)));
        context_->SetDensityIndependentPixelRatio(displayDensityScale_);
    }
}

bool DiagnosticHud::isHoveringInteractiveElement() const noexcept {
    if (context_ == nullptr) {
        return false;
    }
    Rml::Element* hoveredElement = context_->GetHoverElement();
    while (hoveredElement != nullptr) {
        if (hoveredElement->GetTagName() == "button") {
            return true;
        }
        hoveredElement = hoveredElement->GetParentNode();
    }
    return false;
}

void DiagnosticHud::processMouseMotion(float logicalPositionX, float logicalPositionY) {
    if (context_ == nullptr) {
        return;
    }
    const int pixelX = static_cast<int>(std::lround(logicalPositionX * displayDensityScale_));
    const int pixelY = static_cast<int>(std::lround(logicalPositionY * displayDensityScale_));
    context_->ProcessMouseMove(pixelX, pixelY, 0);
}

bool DiagnosticHud::processMouseButtonDown(float logicalPositionX, float logicalPositionY, int buttonIndex) {
    if (context_ == nullptr) {
        return false;
    }
    processMouseMotion(logicalPositionX, logicalPositionY);
    const bool hoveringButton = isHoveringInteractiveElement();
    context_->ProcessMouseButtonDown(buttonIndex, 0);
    return hoveringButton;
}

bool DiagnosticHud::processMouseButtonUp(float logicalPositionX, float logicalPositionY, int buttonIndex) {
    if (context_ == nullptr) {
        return false;
    }
    processMouseMotion(logicalPositionX, logicalPositionY);
    const bool hoveringButton = isHoveringInteractiveElement();
    context_->ProcessMouseButtonUp(buttonIndex, 0);
    return hoveringButton;
}

double DiagnosticHud::consumePendingTimeJumpSeconds() noexcept {
    const double queuedSeconds = pendingTimeJumpSeconds_;
    pendingTimeJumpSeconds_ = 0.0;
    return queuedSeconds;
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

    const double elapsedSeconds = report.planetDiagnostics.elapsedTimeSeconds;
    const char* clockStatus = report.isSimulationPaused ? "[PAUSED]" : "[LIVE]";
    if (elapsedSeconds >= kSecondsPerJulianYear) {
        std::snprintf(formattedText, sizeof(formattedText), "%s t = %.2f y", clockStatus, elapsedSeconds / kSecondsPerJulianYear);
    } else if (elapsedSeconds >= kSecondsPerDay) {
        std::snprintf(formattedText, sizeof(formattedText), "%s t = %.2f d", clockStatus, elapsedSeconds / kSecondsPerDay);
    } else {
        std::snprintf(formattedText, sizeof(formattedText), "%s t = %.1f s", clockStatus, elapsedSeconds);
    }
    setElementText("time-badge", formattedText);

    std::snprintf(
        formattedText,
        sizeof(formattedText),
        "%.0f FPS · GPU %.2f ms",
        report.frameRateFramesPerSecond,
        report.gpuDispatchMilliseconds
    );
    setElementText("performance-badge", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.4e kg", report.planetDiagnostics.totalFluidMassKilograms);
    setElementText("global-mass", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%+.2e", report.planetDiagnostics.relativeMassDrift);
    setElementText("global-mass-drift", formattedText);

    std::snprintf(formattedText, sizeof(formattedText), "%.4e J", report.planetDiagnostics.totalThermalEnergyJoules);
    setElementText("global-thermal", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%.4e J", report.planetDiagnostics.totalRadiatedEnergyJoules);
    setElementText("global-radiated-energy", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%.3e W", report.planetDiagnostics.instantaneousRadiatedPowerWatts);
    setElementText("global-radiated-power", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%+.2e", report.planetDiagnostics.relativeEnergyBudgetDrift);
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
        "%u globe + %u surface",
        report.gpuPlanetCellCount,
        report.gpuSurfaceCellCount
    );
    setElementText("gpu-compute-grid", formattedText);

    std::snprintf(
        formattedText,
        sizeof(formattedText),
        "%u P-core · %u E-core",
        report.performanceCoreWorkerCount,
        report.efficiencyCoreWorkerCount
    );
    setElementText("cpu-thread-pools", formattedText);

    if (Rml::Element* crosshairElement = document_->GetElementById("crosshair")) {
        crosshairElement->SetProperty(
            "display",
            report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels ? "block" : "none"
        );
    }

    if (report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
        setElementText("inspector-heading", "SURFACE CONTINUUM INSPECTOR (CROSSHAIR)");
        const auto& sample = report.inspectedVoxelColumn;
        if (sample.hasValidHit) {
            std::snprintf(formattedText, sizeof(formattedText), "E %+.1f m, N %+.1f m",
                          sample.localEastMeters, sample.localNorthMeters);
            setElementText("inspect-location", formattedText);

            const auto properties = simulation::material::getMaterialProperties(sample.materialIdentifier);
            const char* phaseTag = simulation::material::isMoltenMaterial(sample.materialIdentifier)
                ? "Molten"
                : (properties.phase == simulation::material::MaterialPhase::Liquid ? "Liquid" : "Solid");
            std::snprintf(formattedText, sizeof(formattedText), "%.*s (%s)",
                          static_cast<int>(properties.displayName.size()), properties.displayName.data(), phaseTag);
            setElementText("inspect-material", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "voxel %+d + %u/16 (%.2f mm)",
                          sample.integerVoxelTopIndex, sample.surfaceLayerSixteenths, sample.surfaceLayerMillimeters);
            setElementText("inspect-voxel-layer", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "%.2f m (%+.3f m)",
                          sample.fluidDepthMeters, sample.continuousSurfaceHeightMeters);
            setElementText("inspect-depth", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "%+.4f m/s", sample.depthRateMetersPerSecond);
            setElementText("inspect-depth-rate", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "%.2f K", sample.temperatureKelvin);
            setElementText("inspect-temperature", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.4e K/s", sample.temperatureRateKelvinPerSecond);
            setElementText("inspect-temperature-rate", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.3e W/m^2", sample.outgoingLongwaveFluxWattsPerSquareMeter);
            setElementText("inspect-radiative-flux", formattedText);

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
            setElementText("inspect-radiative-flux", "-");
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
            const auto cellProperties = simulation::material::getMaterialProperties(cell.materialIdentifier);
            const char* cellPhaseTag = simulation::material::isMoltenMaterial(cell.materialIdentifier)
                ? "Molten Ocean"
                : "Global Continuum";
            std::snprintf(formattedText, sizeof(formattedText), "%.*s (%s)",
                          static_cast<int>(cellProperties.displayName.size()), cellProperties.displayName.data(), cellPhaseTag);
            setElementText("inspect-material", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "area %.0f km^2", cell.cellAreaSquareMeters * 1.0e-6);
            setElementText("inspect-voxel-layer", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f m (%+.2f m)",
                          cell.fluidDepthMeters, cell.surfaceElevationOffsetMeters);
            setElementText("inspect-depth", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.3e m/s", cell.depthRateMetersPerSecond);
            setElementText("inspect-depth-rate", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f K", cell.temperatureKelvin);
            setElementText("inspect-temperature", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.3e K/s", cell.temperatureRateKelvinPerSecond);
            setElementText("inspect-temperature-rate", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.3e W/m^2", cell.outgoingLongwaveFluxWattsPerSquareMeter);
            setElementText("inspect-radiative-flux", formattedText);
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
