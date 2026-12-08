#include "ui/inspection/fn/ApplyMaterialInspectorToDocument.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "ui/binding/fn/NormalizeDisplayedDegrees.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

void formatMaterialAndPhaseLabel(
    char* buffer,
    std::size_t bufferCapacity,
    simulation::material::MaterialIdentifier materialIdentifier,
    double solidFraction
) noexcept {
    const auto properties = simulation::material::getMaterialProperties(materialIdentifier);
    if (solidFraction >= 0.995) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Solid)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    } else if (solidFraction >= simulation::material::rheologicalLockupSolidFraction) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Locked Crust · %.0f%%)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data(), solidFraction * 100.0
        );
    } else if (solidFraction > 0.005) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Solidifying · %.0f%%)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data(), solidFraction * 100.0
        );
    } else if (simulation::material::isMoltenMaterial(materialIdentifier)) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Molten)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    } else if (properties.phase == simulation::material::MaterialPhase::Liquid) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Liquid)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    } else if (properties.phase == simulation::material::MaterialPhase::Granular) {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Granular)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    } else {
        std::snprintf(
            buffer, bufferCapacity, "%.*s (Solid)",
            static_cast<int>(properties.displayName.size()), properties.displayName.data()
        );
    }
}

void formatViscosityLabel(char* buffer, std::size_t bufferCapacity, double viscosityPascalSeconds) noexcept {
    if (viscosityPascalSeconds >= 1.0e11) {
        std::snprintf(buffer, bufferCapacity, "Locked Solid (>= 1e12 Pa*s)");
    } else if (viscosityPascalSeconds >= 1000.0) {
        std::snprintf(buffer, bufferCapacity, "%.2e Pa*s", viscosityPascalSeconds);
    } else {
        std::snprintf(buffer, bufferCapacity, "%.4f Pa*s", viscosityPascalSeconds);
    }
}

void clearMaterialInspectorFields(Rml::ElementDocument& document) {
    constexpr std::array fieldIdentifiers{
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
    for (const char* fieldIdentifier : fieldIdentifiers) {
        if (Rml::Element* field = document.GetElementById(fieldIdentifier);
            field != nullptr && field->GetInnerRML() != "-") {
            field->SetInnerRML("-");
        }
    }
}

} // namespace

void applyMaterialInspectorToDocument(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report
) {
    char formattedText[192]{};

    if (Rml::Element* crosshairElement = document.GetElementById("crosshair")) {
        crosshairElement->SetProperty(
            "display",
            report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels ? "block" : "none"
        );
    }

    if (report.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
        setDocumentElementText(document, "inspector-heading", "SURFACE CONTINUUM INSPECTOR (CROSSHAIR)");
        const auto& sample = report.inspectedVoxelColumn;
        if (sample.hasValidHit) {
            if (std::abs(sample.localEastMeters) >= 10000.0 || std::abs(sample.localNorthMeters) >= 10000.0) {
                std::snprintf(formattedText, sizeof(formattedText), "E %+.1f km, N %+.1f km",
                              sample.localEastMeters * 1.0e-3, sample.localNorthMeters * 1.0e-3);
            } else {
                std::snprintf(formattedText, sizeof(formattedText), "E %+.1f m, N %+.1f m",
                              sample.localEastMeters, sample.localNorthMeters);
            }
            setDocumentElementText(document, "inspect-location", formattedText);

            formatMaterialAndPhaseLabel(formattedText, sizeof(formattedText), sample.materialIdentifier, sample.solidFraction);
            setDocumentElementText(document, "inspect-material", formattedText);

            std::snprintf(formattedText, sizeof(formattedText), "voxel %+d + %u/16 (%.2f mm)",
                          sample.integerVoxelTopIndex, sample.surfaceLayerSixteenths, sample.surfaceLayerMillimeters);
            setDocumentElementText(document, "inspect-voxel-layer", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f m (%+.3f m)",
                          sample.fluidDepthMeters, sample.continuousSurfaceHeightMeters);
            setDocumentElementText(document, "inspect-depth", formattedText);
            if (sample.depthRateMetersPerSecond) {
                std::snprintf(formattedText, sizeof(formattedText), "%+.4f m/s", *sample.depthRateMetersPerSecond);
            }
            setDocumentElementText(document, "inspect-depth-rate", sample.depthRateMetersPerSecond ? formattedText : "-");
            std::snprintf(formattedText, sizeof(formattedText), "%.2f K", sample.temperatureKelvin);
            setDocumentElementText(document, "inspect-temperature", formattedText);
            if (sample.temperatureRateKelvinPerSecond) {
                std::snprintf(formattedText, sizeof(formattedText), "%+.4e K/s", *sample.temperatureRateKelvinPerSecond);
            }
            setDocumentElementText(
                document, "inspect-temperature-rate", sample.temperatureRateKelvinPerSecond ? formattedText : "-"
            );
            std::snprintf(formattedText, sizeof(formattedText), "%.3e W/m^2", sample.outgoingLongwaveFluxWattsPerSquareMeter);
            setDocumentElementText(document, "inspect-radiative-flux", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.1f kg/m^3", sample.densityKilogramsPerCubicMeter);
            setDocumentElementText(document, "inspect-density", formattedText);
            formatViscosityLabel(formattedText, sizeof(formattedText), sample.viscosityPascalSeconds);
            setDocumentElementText(document, "inspect-viscosity", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.2f / %+.2f / %.2f m/s",
                          sample.flowEastMetersPerSecond, sample.flowNorthMetersPerSecond, sample.flowSpeedMetersPerSecond);
            setDocumentElementText(document, "inspect-velocity", formattedText);
        } else {
            setDocumentElementText(document, "inspect-location", "Aim crosshair at surface");
            clearMaterialInspectorFields(document);
        }
    } else {
        setDocumentElementText(document, "inspector-heading", "PLANET CELL INSPECTOR (CURSOR · CLICK TO LAND)");
        if (report.hasInspectedPlanetCell) {
            const auto& cell = report.inspectedPlanetCell;
            std::snprintf(formattedText, sizeof(formattedText), "SCVT #%u (%u-gon) · %+.1f, %+.1f deg",
                          cell.cellIndex,
                          static_cast<unsigned int>(cell.polygonVertexCount),
                          normalizeDisplayedDegrees(cell.latitudeDegrees, 0.05),
                          normalizeDisplayedDegrees(cell.longitudeDegrees, 0.05));
            setDocumentElementText(document, "inspect-location", formattedText);
            formatMaterialAndPhaseLabel(formattedText, sizeof(formattedText), cell.materialIdentifier, cell.solidFraction);
            setDocumentElementText(document, "inspect-material", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "area %.0f km^2", cell.cellAreaSquareMeters * 1.0e-6);
            setDocumentElementText(document, "inspect-voxel-layer", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f m (%+.2f m)",
                          cell.fluidDepthMeters, cell.surfaceElevationOffsetMeters);
            setDocumentElementText(document, "inspect-depth", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.3e m/s", cell.depthRateMetersPerSecond);
            setDocumentElementText(document, "inspect-depth-rate", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.2f K", cell.temperatureKelvin);
            setDocumentElementText(document, "inspect-temperature", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.3e K/s", cell.temperatureRateKelvinPerSecond);
            setDocumentElementText(document, "inspect-temperature-rate", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.3e W/m^2", cell.outgoingLongwaveFluxWattsPerSquareMeter);
            setDocumentElementText(document, "inspect-radiative-flux", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%.1f kg/m^3", cell.densityKilogramsPerCubicMeter);
            setDocumentElementText(document, "inspect-density", formattedText);
            formatViscosityLabel(formattedText, sizeof(formattedText), cell.viscosityPascalSeconds);
            setDocumentElementText(document, "inspect-viscosity", formattedText);
            std::snprintf(formattedText, sizeof(formattedText), "%+.2f / %+.2f / %.2f m/s",
                          cell.flowEastMetersPerSecond, cell.flowNorthMetersPerSecond, cell.flowSpeedMetersPerSecond);
            setDocumentElementText(document, "inspect-velocity", formattedText);
        } else {
            setDocumentElementText(document, "inspect-location", "Hover planet globe to inspect");
            clearMaterialInspectorFields(document);
        }
    }
}

} // namespace derivean::application::ui
