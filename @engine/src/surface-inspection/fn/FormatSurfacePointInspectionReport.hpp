#pragma once

#include "surface-inspection/schema/SurfaceInspectionOverlayContent.hpp"
#include "surface-inspection/schema/SurfacePointInspectionReport.hpp"

#include <string>
#include <string_view>

namespace derivean::engine::surfaceInspection {

// Serializes the complete 4-section report into canonical deterministic JSON (full English keys, zero NaN/Inf).
[[nodiscard]] std::string formatSurfacePointInspectionJson(const SurfacePointInspectionReport& report);

// Formats a concise single-click clipboard summary containing all 4 sections and the direct reproduction line.
[[nodiscard]] std::string formatSurfacePointInspectionClipboardSummary(const SurfacePointInspectionReport& report);

// Formats dense, scannable Key/Value RML rows for the wide 4-column Surface Inspector HUD overlay.
[[nodiscard]] SurfaceInspectionOverlayContent formatSurfacePointInspectionOverlayContent(
    const SurfacePointInspectionReport& report);

namespace detail {

[[nodiscard]] double cleanInspectionDisplayZero(double value, double epsilon = 1.0e-9) noexcept;
[[nodiscard]] std::string formatInspectionCompactDistance(double meters);
[[nodiscard]] std::string formatInspectionSignedMeters(double meters);
[[nodiscard]] std::string formatInspectionCoordinateLatitude(double degrees);
[[nodiscard]] std::string formatInspectionCoordinateLongitude(double degrees);
[[nodiscard]] std::string_view inspectionCompassCardinal(double degrees) noexcept;
[[nodiscard]] std::string summarizeActiveMesoOperatorsCompact(const LiveMesoInspectionSample& liveMeso);
[[nodiscard]] std::string summarizeAnchorMechanismCompact(const SurfaceInspectionAnchorSlot& anchor);
[[nodiscard]] std::string summarizeArchetypeBlendCompact(const SurfaceInspectionGeology& geology);

} // namespace detail

} // namespace derivean::engine::surfaceInspection
