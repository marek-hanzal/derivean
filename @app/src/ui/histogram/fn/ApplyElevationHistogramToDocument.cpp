#include "ui/histogram/fn/ApplyElevationHistogramToDocument.hpp"

#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::ui {

namespace {

void formatElevationMetersCompact(char* buffer, std::size_t bufferCapacity, double elevationMeters) noexcept {
    if (std::abs(elevationMeters) >= 1000.0) {
        std::snprintf(buffer, bufferCapacity, "%+.2f km", elevationMeters * 1.0e-3);
    } else {
        std::snprintf(buffer, bufferCapacity, "%+.0f m", elevationMeters);
    }
}

} // namespace

void applyElevationHistogramToDocument(
    Rml::ElementDocument& document,
    const simulation::planet::ElevationHistogram& histogram
) {
    char formattedText[192]{};
    // Update live 16-bin area-weighted hypsometric elevation histogram bars and quantiles.
    double peakBinFraction = 0.0;
    for (std::uint32_t binIndex = 0U; binIndex < simulation::planet::kElevationHistogramBinCount; ++binIndex) {
        peakBinFraction = std::max(peakBinFraction, histogram.binAreaFractions[binIndex]);
    }
    const double inversePeakFraction = (peakBinFraction > 1.0e-12) ? (1.0 / peakBinFraction) : 0.0;
    for (std::uint32_t binIndex = 0U; binIndex < simulation::planet::kElevationHistogramBinCount; ++binIndex) {
        char barIdentifier[48]{};
        std::snprintf(barIdentifier, sizeof(barIdentifier), "elevation-histogram-bar-%u", binIndex);
        if (Rml::Element* barElement = document.GetElementById(barIdentifier)) {
            const double normalizedHeight = std::clamp(
                histogram.binAreaFractions[binIndex] * inversePeakFraction,
                0.0,
                1.0
            );
            const double barHeightDensityPixels = 2.0 + normalizedHeight * 32.0;
            std::snprintf(formattedText, sizeof(formattedText), "%.1fdp", barHeightDensityPixels);
            barElement->SetProperty("height", formattedText);
        }
    }

    char minimumLabel[32]{};
    char medianLabel[32]{};
    char maximumLabel[32]{};
    char percentile10Label[32]{};
    char meanLabel[32]{};
    char percentile90Label[32]{};
    formatElevationMetersCompact(minimumLabel, sizeof(minimumLabel), histogram.minimumElevationMeters);
    formatElevationMetersCompact(medianLabel, sizeof(medianLabel), histogram.percentile50ElevationMeters);
    formatElevationMetersCompact(maximumLabel, sizeof(maximumLabel), histogram.maximumElevationMeters);
    formatElevationMetersCompact(percentile10Label, sizeof(percentile10Label), histogram.percentile10ElevationMeters);
    formatElevationMetersCompact(meanLabel, sizeof(meanLabel), histogram.meanElevationMeters);
    formatElevationMetersCompact(percentile90Label, sizeof(percentile90Label), histogram.percentile90ElevationMeters);

    std::snprintf(formattedText, sizeof(formattedText), "%s / %s / %s", minimumLabel, medianLabel, maximumLabel);
    setDocumentElementText(document, "elevation-histogram-extrema", formattedText);
    std::snprintf(formattedText, sizeof(formattedText), "%s / %s / %s", percentile10Label, meanLabel, percentile90Label);
    setDocumentElementText(document, "elevation-histogram-spread", formattedText);
}

} // namespace derivean::application::ui
