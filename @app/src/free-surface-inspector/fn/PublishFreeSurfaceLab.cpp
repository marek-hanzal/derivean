#include "ui/service/DiagnosticHud.hpp"

#include "free-surface-inspector/schema/FreeSurfaceLabReading.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {
namespace {

void publishDepthProfile(Rml::ElementDocument& document, std::span<const double> offsets, double halfScaleMeters) {
    auto* profile = document.GetElementById("free-surface-profile");
    if (!profile) return;
    Rml::String markup;
    for (double offset : offsets) {
        const double verticalPercent = halfScaleMeters > 0.0 ? 50.0 - 50.0 * offset / halfScaleMeters : 50.0;
        char column[140];
        std::snprintf(column, sizeof(column),
            "<div class=\"profile-cell\"><div class=\"profile-level\" style=\"top:%.4f%%\"/></div>",
            std::clamp(verticalPercent, 1.0, 99.0));
        markup += column;
    }
    profile->SetInnerRML(markup);
}

void publishThermalLayers(Rml::ElementDocument& document, const FreeSurfaceLabReading& reading) {
    using namespace simulation::conductiveLayerColumn;
    using namespace simulation::layeredCoolingChannel;
    const auto& properties = *reading.columnProperties;
    const auto layers = reading.centerLayers;
    const double skin = readSolidSkinMeters(layers, properties, reading.surfaceTemperatureKelvin);
    double liquidMass = 0.0;
    for (const auto& layer : layers) liquidMass += layerLiquidMassKilograms(layer, properties);
    setDocumentElementNumber(document, "free-surface-temperature", "%.1f K", reading.surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "free-surface-bottom-temperature", "%.1f K", layerTemperatureKelvin(layers.back(), properties));
    setDocumentElementNumber(document, "free-surface-skin", "%.2f mm", 1000.0 * skin);
    setDocumentElementNumber(document, "free-surface-liquid", "%.2f%%", 100.0 * liquidMass / columnMassKilograms(layers));

    auto* profile = document.GetElementById("free-surface-depth-colors");
    if (!profile) return;
    constexpr double initialPlotDepthMeters = 0.02;
    const double plotDepth = std::min(reading.centerDepthMeters, std::max(initialPlotDepthMeters, 2.0 * skin));
    setDocumentElementNumber(document, "free-surface-depth-scale", "%.0f mm deep", 1000.0 * plotDepth);
    double depth = 0.0;
    Rml::String markup;
    for (const auto& layer : layers) {
        const double lowerDepth = std::min(plotDepth, depth + layerThicknessMeters(layer, properties));
        const double liquid = layerLiquidMassKilograms(layer, properties) / layer.massKilograms;
        char band[150];
        std::snprintf(band, sizeof(band),
            "<div class=\"thermal-layer-sample\" style=\"left:%.5f%%;width:%.5f%%;background-color:#%02x%02x%02x\"/>",
            100.0 * depth / plotDepth, 100.0 * (lowerDepth - depth) / plotDepth,
            static_cast<unsigned int>(std::lerp(69.0, 237.0, liquid)),
            static_cast<unsigned int>(std::lerp(127.0, 166.0, liquid)),
            static_cast<unsigned int>(std::lerp(177.0, 94.0, liquid)));
        markup += band;
        depth = lowerDepth;
        if (depth >= plotDepth) break;
    }
    profile->SetInnerRML(markup);
}

} // namespace

void DiagnosticHud::publishFreeSurfaceLab(const FreeSurfaceLabReading& reading) {
    if (!document_) return;
    const auto offsets = reading.surfaceOffsetsMeters;
    const auto extremes = std::ranges::minmax(offsets);
    const double reliefMeters = extremes.max - extremes.min;
    const double halfScaleMeters = std::max(std::abs(extremes.min), std::abs(extremes.max));
    const double elapsed = reading.elapsedSeconds;
    if (elapsed < 60.0) {
        setDocumentElementNumber(*document_, "free-surface-clock", "%.1f s", elapsed);
    } else if (elapsed < 3600.0) {
        setDocumentElementNumber(*document_, "free-surface-clock", "%.1f min", elapsed / 60.0);
    } else {
        setDocumentElementNumber(*document_, "free-surface-clock", "%.2f h", elapsed / 3600.0);
    }
    setDocumentElementText(*document_, "free-surface-start", reading.flatStart ? "Flat level" : "Raised band");
    setDocumentElementText(*document_, "free-surface-status", reading.solid ? "Solid" : reading.jumping ? "Advancing…" : "Cooling");
    setDocumentElementNumber(*document_, "free-surface-center", "%.3f m", reading.centerDepthMeters);
    setDocumentElementNumber(*document_, "free-surface-speed", "%.3f m/s", reading.peakFlowMetersPerSecond);
    publishThermalLayers(*document_, reading);
    setDocumentElementNumber(*document_, "free-surface-radiated", "%.3e J", reading.radiatedJoules);
    setDocumentElementNumber(*document_, "free-surface-energy-drift", "%+.2e", reading.relativeEnergyDrift);
    setDocumentElementNumber(*document_, "free-surface-relief-initial", "%.2f mm", reading.initialReliefMeters * 1000.0);
    setDocumentElementNumber(*document_, "free-surface-relief-current", "%.2f mm", reliefMeters * 1000.0);
    setDocumentElementNumber(*document_, "free-surface-profile-scale", "±%.2f mm", halfScaleMeters * 1000.0);
    publishDepthProfile(*document_, offsets, halfScaleMeters);
}

} // namespace derivean::application::ui
