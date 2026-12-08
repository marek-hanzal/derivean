#include "GpuContractTests.hpp"

#include "ui/service/DiagnosticHud.hpp"
#include "world/type/FrameDiagnosticReport.hpp"

#include <RmlUi/Core/Core.h>
#include <array>
#include <cstdio>

namespace derivean::application::test {

bool verifyMaterialInspectorClearsStaleValues(const render::device::GraphicsDevice& graphicsDevice) {
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, 1280U, 720U, 1.0f)) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context != nullptr && context->GetNumDocuments() > 0 ? context->GetDocument(0) : nullptr;
    if (document == nullptr) {
        return false;
    }
    const auto* location = document->GetElementById("inspect-location");
    if (location == nullptr) {
        return false;
    }

    constexpr std::array inspectorFields{
        "inspect-material",
        "inspect-voxel-layer",
        "inspect-depth",
        "inspect-depth-rate",
        "inspect-temperature",
        "inspect-temperature-rate",
        "inspect-radiative-flux",
        "inspect-density",
        "inspect-viscosity",
        "inspect-velocity",
    };
    const auto verifyFields = [&](const char* description, bool hasHit) {
        bool passed = true;
        for (const char* fieldName : inspectorFields) {
            const auto* field = document->GetElementById(fieldName);
            const auto text = field != nullptr ? field->GetInnerRML() : Rml::String{};
            const bool textMatches = hasHit ? !text.empty() && text != "-" : text == "-";
            if (field == nullptr || !textMatches) {
                std::fprintf(stderr, "[test-gpu] #361 %s: %s = '%s'\n", description, fieldName, text.c_str());
                passed = false;
            }
        }
        if (!hasHit && location->GetInnerRML() != "Hover planet globe to inspect") {
            std::fprintf(stderr, "[test-gpu] #361 %s: incorrect orbit inspection prompt\n", description);
            passed = false;
        }
        std::printf("[test-gpu] #361 %s (%s)\n", description, passed ? "PASS" : "FAIL");
        return passed;
    };

    engine::world::FrameDiagnosticReport report{};
    report.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    report.hasInspectedPlanetCell = true;
    report.inspectedPlanetCell.cellIndex = 42U;
    report.inspectedPlanetCell.temperatureKelvin = 975.0;
    diagnosticHud.updateTelemetry(report);
    bool passed = verifyFields("orbit hit fills the inspector", true);

    report.hasInspectedPlanetCell = false;
    diagnosticHud.updateTelemetry(report);
    passed = verifyFields("cursor leaves the globe", false) && passed;

    report.hasInspectedPlanetCell = true;
    diagnosticHud.updateTelemetry(report);
    passed = verifyFields("cursor reenters the globe", true) && passed;

    report.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
    report.inspectedVoxelColumn.hasValidHit = true;
    report.inspectedVoxelColumn.depthRateMetersPerSecond = 0.125;
    report.inspectedVoxelColumn.temperatureRateKelvinPerSecond = -0.5;
    diagnosticHud.updateTelemetry(report);
    passed = verifyFields("surface hit fills the inspector", true) && passed;

    report.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    report.hasInspectedPlanetCell = false;
    diagnosticHud.updateTelemetry(report);
    return verifyFields("surface to orbit without a hit", false) && passed;
}

} // namespace derivean::application::test
