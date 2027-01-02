#pragma once

#include "temporal-super-resolution/fn/TemporalResolutionModeMetadata.hpp"
#include "ui/diagnostics/schema/PerformanceOverlayContext.hpp"
#include "ui/diagnostics/schema/PerformanceOverlayLines.hpp"
#include "ui/diagnostics/schema/PerformanceRollingSummary.hpp"

#include <cmath>
#include <format>
#include <string>
#include <string_view>

namespace derivean::application::ui {

[[nodiscard]] inline PerformanceOverlayLines formatPerformanceOverlay(const PerformanceRollingSummary& summary,
                                                                      const PerformanceOverlayContext& context) {
    PerformanceOverlayLines lines{};
    if (summary.sampleCount == 0U) {
        lines.performanceLine = "-- FPS · -- ms (p99 --) · CPU -- · GPU enc -- ms";
    } else {
        lines.performanceLine =
            std::format("{:.1f} FPS · {:.1f} ms (p99 {:.1f}) · CPU {:.1f} · GPU enc {:.1f} ms", summary.framesPerSecond,
                        summary.averageFrameTimeMilliseconds, summary.ninetyNinthPercentileFrameTimeMilliseconds,
                        summary.averageCpuWorkMilliseconds, summary.averageGpuEncodeMilliseconds);
    }

    if (context.surfaceModeActive && context.internalRenderWidthPixels > 0U &&
        context.internalRenderHeightPixels > 0U) {
        const std::string_view modeTag =
            render::temporalSuperResolution::temporalResolutionModeCompactTag(context.temporalResolutionMode);
        if (context.internalRenderWidthPixels != context.renderWidthPixels ||
            context.internalRenderHeightPixels != context.renderHeightPixels) {
            const int scalePercent = static_cast<int>(std::lround(context.temporalRenderScale * 100.0f));
            lines.rendererLine =
                std::format("Adaptive GPU ({} max patches) · {}x{}->{}x{} ({}% {})", context.activeMeshletCount,
                            context.internalRenderWidthPixels, context.internalRenderHeightPixels,
                            context.renderWidthPixels, context.renderHeightPixels, scalePercent, modeTag);
        } else if (context.temporalResolutionMode == render::temporalSuperResolution::TemporalResolutionMode::Native) {
            lines.rendererLine =
                std::format("Adaptive GPU ({} max patches) · {}x{} (Native)", context.activeMeshletCount,
                            context.renderWidthPixels, context.renderHeightPixels);
        } else {
            lines.rendererLine =
                std::format("Adaptive GPU ({} max patches) · {}x{} (TSR {})", context.activeMeshletCount,
                            context.renderWidthPixels, context.renderHeightPixels, modeTag);
        }
    } else {
        lines.rendererLine = std::format("Adaptive GPU ({} max patches) · {}x{}", context.activeMeshletCount,
                                         context.renderWidthPixels, context.renderHeightPixels);
    }

    const std::string_view commitHash =
        context.buildCommitShortHash.empty() ? std::string_view{"unknown"} : context.buildCommitShortHash;
    if (!context.hasPlanet) {
        lines.contextLine = std::format("No planet · {}", commitHash);
    } else if (context.surfaceModeActive) {
        const std::string_view archetypeLabel =
            context.dominantArchetypeLabel.empty() ? std::string_view{"Surface"} : context.dominantArchetypeLabel;
        lines.contextLine = std::format("{} · Seed {} · {}", archetypeLabel, context.planetSeed, commitHash);
    } else {
        lines.contextLine = std::format("Orbital · Seed {} · {}", context.planetSeed, commitHash);
    }
    if (context.clayGeometryMode) {
        lines.contextLine += " · CLAY";
    }
    return lines;
}

} // namespace derivean::application::ui
