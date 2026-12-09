#include "free-surface-bending-inspector/fn/PublishFreeSurfaceBendingStress.hpp"

#include "free-surface-inspector/fn/PublishStripProfile.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

namespace derivean::application::ui {
namespace {

constexpr double pascalsPerMegapascal = 1.0e6;
constexpr double displayedIncrementPascals = 0.001 * pascalsPerMegapascal;

double displayStressMegapascals(double stressPascals) noexcept {
    return std::round(stressPascals / displayedIncrementPascals) * (displayedIncrementPascals / pascalsPerMegapascal);
}

void publishPeakTension(Rml::ElementDocument& document, const char* identifier, std::span<const double> upperStressPascals,
    double cellLengthMeters, double surfaceSign, double peakPascals) {
    const double displayPeakMegapascals = displayStressMegapascals(peakPascals);
    char measure[40];
    std::snprintf(measure, sizeof(measure), "%.3f MPa", displayPeakMegapascals);
    std::string label = measure;
    if (displayPeakMegapascals > 0.0) {
        constexpr std::size_t maximumLabeledPeaks = 2;
        std::size_t numberOfPeaks = 0;
        for (std::size_t sample = 0; sample < upperStressPascals.size(); ++sample) {
            if (displayStressMegapascals(surfaceSign * upperStressPascals[sample]) != displayPeakMegapascals) continue;
            if (numberOfPeaks < maximumLabeledPeaks) {
                // Sample zero is the first interior cell, after one unsampled cell at the west end.
                const double positionMeters = (static_cast<double>(sample) + 1.5) * cellLengthMeters;
                char position[28];
                std::snprintf(position, sizeof(position), "%.1f", positionMeters);
                label += numberOfPeaks == 0 ? " · " : "/";
                label += position;
            }
            ++numberOfPeaks;
        }
        label += " m";
        if (numberOfPeaks > maximumLabeledPeaks) {
            label += " +" + std::to_string(numberOfPeaks - maximumLabeledPeaks);
        }
    }
    setDocumentElementText(document, identifier, label.c_str());
}

} // namespace

void publishFreeSurfaceBendingStress(Rml::ElementDocument& document, std::span<const double> upperStressPascals,
    double cellLengthMeters) {
    if (upperStressPascals.empty()) return;
    const auto extremes = std::ranges::minmax(upperStressPascals);
    const double upperPeakPascals = std::max(0.0, extremes.max);
    const double lowerPeakPascals = std::max(0.0, -extremes.min);
    const double peakPascals = std::max(upperPeakPascals, lowerPeakPascals);
    const double displayScaleMegapascals = displayStressMegapascals(peakPascals);
    const double halfScalePascals = displayScaleMegapascals > 0.0 ? peakPascals : 0.0;
    publishPeakTension(document, "free-surface-upper-tension", upperStressPascals, cellLengthMeters, 1.0, upperPeakPascals);
    publishPeakTension(document, "free-surface-lower-tension", upperStressPascals, cellLengthMeters, -1.0, lowerPeakPascals);
    setDocumentElementNumber(document, "free-surface-stress-scale", "±%.3f MPa", displayScaleMegapascals);
    publishStripProfile(document, "free-surface-stress-profile", upperStressPascals, halfScalePascals, 1);
}

} // namespace derivean::application::ui
