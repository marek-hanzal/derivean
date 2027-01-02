#pragma once

#include "interface-backend/schema/SurfaceInspectorOverlayCacheState.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-inspection/fn/FormatSurfacePointInspectionReport.hpp"
#include "surface-inspection/fn/SurfaceInspectionCamera.hpp"
#include "surface-inspection/schema/SurfacePointInspectionReport.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <cmath>
#include <format>
#include <string>

namespace derivean::render::interfaceBackend {

// Escapes plain text for RML inner markup.
[[nodiscard]] inline std::string escapeSurfaceInspectorLabel(std::string_view text) {
    std::string escaped;
    escaped.reserve(text.size());
    for (const char character : text) {
        switch (character) {
        case '&':
            escaped += "&amp;";
            break;
        case '<':
            escaped += "&lt;";
            break;
        case '>':
            escaped += "&gt;";
            break;
        default:
            escaped.push_back(character);
            break;
        }
    }
    return escaped;
}

// Updates the shared wide 4-column Surface Inspector overlay DOM and projects the 3D hit pin into screen space.
// Used identically by both @app (3D surface mode) and @sandbox with zero duplicated UI formatting.
inline void updateSurfaceInspectorOverlayDocument(
    Rml::ElementDocument& document, const engine::surfaceInspection::SurfacePointInspectionReport* report, bool visible,
    std::uint64_t reportRevision, SurfaceInspectorOverlayCacheState& cacheState,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, double stageWidthLogical, double stageHeightLogical,
    double viewportAspectRatio) {
    const bool showOverlay = visible && report != nullptr;
    if (!showOverlay && cacheState.initialized && !cacheState.lastOverlayVisible) {
        return;
    }

    Rml::Element* overlayElement = document.GetElementById("surfaceInspectorOverlay");
    Rml::Element* pinLayerElement = document.GetElementById("surfaceInspectionPinLayer");
    if (overlayElement == nullptr) {
        return;
    }

    if (!showOverlay) {
        overlayElement->SetProperty("display", "none");
        if (pinLayerElement != nullptr) {
            pinLayerElement->SetProperty("display", "none");
            if (!cacheState.initialized || cacheState.lastPinVisible) {
                pinLayerElement->SetInnerRML("");
            }
        }
        cacheState.initialized = true;
        cacheState.lastOverlayVisible = false;
        cacheState.lastPinVisible = false;
        return;
    }

    if (!cacheState.initialized || !cacheState.lastOverlayVisible) {
        overlayElement->SetProperty("display", "block");
    }
    cacheState.initialized = true;
    cacheState.lastOverlayVisible = true;

    const bool reportChanged = !cacheState.hasCachedReport || cacheState.lastReportRevision != reportRevision;
    if (reportChanged) {
        const engine::surfaceInspection::SurfaceInspectionOverlayContent content =
            engine::surfaceInspection::formatSurfacePointInspectionOverlayContent(*report);

        const auto setMarkup = [&](const char* identifier, const std::string& markupText) {
            if (Rml::Element* target = document.GetElementById(identifier); target != nullptr) {
                target->SetInnerRML(markupText);
            }
        };
        setMarkup("surfaceInspectorHeaderSummary", escapeSurfaceInspectorLabel(content.headerSummary));
        setMarkup("surfaceInspectorColumnLocation", content.locationAndMeshMarkup);
        setMarkup("surfaceInspectorColumnGeology", content.mesoAndArchetypeMarkup);
        setMarkup("surfaceInspectorColumnMaterial", content.materialAndStateMarkup);
        setMarkup("surfaceInspectorColumnIsolation", content.catalogAndReproMarkup);
        setMarkup("surfaceInspectorFooter", escapeSurfaceInspectorLabel(content.footerReproText));
        cacheState.lastPinLabel = content.pinLabel;
        cacheState.lastReportRevision = reportRevision;
        cacheState.hasCachedReport = true;
    }

    if (pinLayerElement == nullptr) {
        return;
    }
    const auto hidePinLayer = [&]() {
        if (cacheState.lastPinVisible) {
            pinLayerElement->SetProperty("display", "none");
            pinLayerElement->SetInnerRML("");
            cacheState.lastPinVisible = false;
        } else {
            pinLayerElement->SetProperty("display", "none");
        }
    };
    if (!report->hit || !(stageWidthLogical > 0.0) || !(stageHeightLogical > 0.0)) {
        hidePinLayer();
        return;
    }

    const auto projected = engine::surfaceInspection::projectSurfaceInspectionPointToScreen(
        explorer, planetRadiusMeters, relief, report->location.worldPositionMeters, viewportAspectRatio,
        engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians);
    if (!projected.has_value() || projected->x < 0.0 || projected->x > 1.0 || projected->y < 0.0 ||
        projected->y > 1.0) {
        hidePinLayer();
        return;
    }

    const double pinLeftLogical = std::round(projected->x * stageWidthLogical * 2.0) * 0.5;
    const double pinTopLogical = std::round(projected->y * stageHeightLogical * 2.0) * 0.5;
    const bool flipTagLeft = projected->x > 0.78;
    const bool pinGeometryChanged =
        !cacheState.lastPinVisible || reportChanged || cacheState.lastPinLeftLogical != pinLeftLogical ||
        cacheState.lastPinTopLogical != pinTopLogical || cacheState.lastFlipTagLeft != flipTagLeft;
    if (!pinGeometryChanged) {
        return;
    }

    const double tagLeftLogical = flipTagLeft ? std::max(8.0, pinLeftLogical - 138.0) : (pinLeftLogical + 16.0);
    const double tagTopLogical = std::max(8.0, pinTopLogical - 22.0);
    const std::string pinMarkup =
        std::format("<div id='surfaceInspectionPin' style='left:{:.1f}dp;top:{:.1f}dp;'>"
                    "<div class='surfaceInspectionPinRing'></div>"
                    "<div class='surfaceInspectionPinTickHorizontal'></div>"
                    "<div class='surfaceInspectionPinTickVertical'></div>"
                    "<div class='surfaceInspectionPinCenter'></div>"
                    "</div>"
                    "<div class='surfaceInspectionPinTag' style='left:{:.1f}dp;top:{:.1f}dp;'>{}</div>",
                    pinLeftLogical, pinTopLogical, tagLeftLogical, tagTopLogical,
                    escapeSurfaceInspectorLabel(cacheState.lastPinLabel));
    if (!cacheState.lastPinVisible) {
        pinLayerElement->SetProperty("display", "block");
    }
    pinLayerElement->SetInnerRML(pinMarkup);
    cacheState.lastPinVisible = true;
    cacheState.lastPinLeftLogical = pinLeftLogical;
    cacheState.lastPinTopLogical = pinTopLogical;
    cacheState.lastFlipTagLeft = flipTagLeft;
}

// Tests whether a logical viewport pointer coordinate falls inside the visible Surface Inspector panel box.
[[nodiscard]] inline bool isPointInsideSurfaceInspectorOverlay(Rml::ElementDocument* document, float logicalCoordinateX,
                                                               float logicalCoordinateY) {
    if (document == nullptr) {
        return false;
    }
    Rml::Element* overlayElement = document->GetElementById("surfaceInspectorOverlay");
    if (overlayElement == nullptr || !overlayElement->IsVisible(true)) {
        return false;
    }
    const Rml::Vector2f origin = overlayElement->GetAbsoluteOffset(Rml::BoxArea::Border);
    const Rml::Vector2f size = overlayElement->GetBox().GetSize(Rml::BoxArea::Border);
    return logicalCoordinateX >= origin.x && logicalCoordinateX <= origin.x + size.x &&
           logicalCoordinateY >= origin.y && logicalCoordinateY <= origin.y + size.y;
}

} // namespace derivean::render::interfaceBackend
