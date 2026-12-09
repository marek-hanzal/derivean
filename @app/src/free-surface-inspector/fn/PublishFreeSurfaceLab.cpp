#include "ui/service/DiagnosticHud.hpp"

#include "free-surface-inspector/fn/PublishStripProfile.hpp"
#include "free-surface-inspector/schema/FreeSurfaceLabReading.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {
namespace {

void publishThermalLayers(Rml::ElementDocument& document, const FreeSurfaceLabReading& reading) {
    using namespace simulation::conductiveLayerColumn;
    using namespace simulation::layeredCoolingChannel;
    const auto& properties = *reading.columnProperties;
    const auto layers = reading.centerLayers;
    const double skin = reading.covered ? layerThicknessMeters(layers.front(), properties) :
        readSolidSkinMeters(layers, properties, reading.surfaceTemperatureKelvin);
    double liquidMass = 0.0;
    for (const auto& layer : layers) liquidMass += layerLiquidMassKilograms(layer, properties);
    setDocumentElementNumber(document, "free-surface-temperature", "%.1f K", reading.surfaceTemperatureKelvin);
    setDocumentElementNumber(document, "free-surface-bottom-temperature", "%.1f K", layerTemperatureKelvin(layers.back(), properties));
    setDocumentElementNumber(document, "free-surface-skin", "%.2f mm", 1000.0 * skin);
    setDocumentElementNumber(document, "free-surface-liquid", "%.2f%%", 100.0 * liquidMass / columnMassKilograms(layers));

    constexpr double initialPlotDepthMeters = 0.02;
    const double plotDepth = std::min(reading.centerDepthMeters, std::max(initialPlotDepthMeters, 2.0 * skin));
    setDocumentElementNumber(document, "free-surface-depth-scale", "%.0f mm deep", 1000.0 * plotDepth);
    if (auto* solidBand = document.GetElementById("free-surface-solid-band")) {
        char width[24];
        std::snprintf(width, sizeof(width), "%.5f%%", 100.0 * std::clamp(skin / plotDepth, 0.0, 1.0));
        solidBand->SetProperty("width", width);
    }
}

} // namespace

void DiagnosticHud::publishFreeSurfaceLab(const FreeSurfaceLabReading& reading) {
    if (!document_) return;
    const auto offsets = reading.surfaceOffsetsMeters;
    const auto extremes = std::ranges::minmax(offsets);
    const double reliefMeters = extremes.max - extremes.min;
    const double maximumOffsetMeters = std::max(std::abs(extremes.min), std::abs(extremes.max));
    constexpr double halfDisplayIncrementMeters = 0.005 / 1000.0;
    const double halfScaleMeters = maximumOffsetMeters < halfDisplayIncrementMeters ? 0.0 : maximumOffsetMeters;
    const double elapsed = reading.elapsedSeconds;
    if (elapsed < 60.0) {
        setDocumentElementNumber(*document_, "free-surface-clock", "%.1f s", elapsed);
    } else if (elapsed < 3600.0) {
        setDocumentElementNumber(*document_, "free-surface-clock", "%.1f min", elapsed / 60.0);
    } else {
        setDocumentElementNumber(*document_, "free-surface-clock", "%.2f h", elapsed / 3600.0);
    }
    setDocumentElementText(*document_, "free-surface-mode", reading.covered ? "Flow below the elastic lid" : "Free surface cooling");
    setDocumentElementText(*document_, "free-surface-start",
        reading.covered ? (reading.flatStart ? "Still liquid" : "Local flow") : (reading.flatStart ? "Flat level" : "Raised band"));
    setDocumentElementText(*document_, "free-surface-status",
        reading.solid ? "Solid" : reading.complete ? "Trial complete" : reading.jumping ? "Advancing…" :
        reading.covered ? "Mechanical trial" : "Cooling");
    if (auto* timeCard = document_->GetElementById("free-surface-time-card")) {
        timeCard->SetClass("covered-trial-active", reading.covered);
    }
    if (auto* cooling = document_->GetElementById("free-surface-cooling-diagnostics")) {
        cooling->SetProperty("display", reading.covered ? "none" : "block");
    }
    if (auto* pressure = document_->GetElementById("free-surface-lid-pressure-row")) {
        pressure->SetProperty("display", reading.covered ? "flex" : "none");
    }
    if (!reading.lidPressureAnomaliesPascals.empty()) {
        const auto pressures = std::ranges::minmax(reading.lidPressureAnomaliesPascals);
        char value[48];
        std::snprintf(value, sizeof(value), "%+.2f / %+.2f Pa", pressures.min, pressures.max);
        setDocumentElementText(*document_, "free-surface-lid-pressure", value);
    }
    setDocumentElementNumber(*document_, "free-surface-center", "%.3f m", reading.centerDepthMeters);
    setDocumentElementNumber(*document_, "free-surface-speed", "%.3f m/s", reading.peakFlowMetersPerSecond);
    publishThermalLayers(*document_, reading);
    setDocumentElementNumber(*document_, "free-surface-radiated", "%.3e J", reading.radiatedJoules);
    setDocumentElementNumber(*document_, "free-surface-energy-drift", "%+.2e", reading.relativeEnergyDrift);
    setDocumentElementNumber(*document_, "free-surface-relief-initial", "%.2f mm", reading.initialReliefMeters * 1000.0);
    setDocumentElementNumber(*document_, "free-surface-relief-current", "%.2f mm", reliefMeters * 1000.0);
    setDocumentElementNumber(*document_, "free-surface-profile-scale", "±%.2f mm", halfScaleMeters * 1000.0);
    publishStripProfile(*document_, "free-surface-profile", offsets, halfScaleMeters);
}

} // namespace derivean::application::ui
