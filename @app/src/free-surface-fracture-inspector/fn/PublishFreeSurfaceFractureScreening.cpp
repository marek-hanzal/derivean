#include "free-surface-fracture-inspector/fn/PublishFreeSurfaceFractureScreening.hpp"

#include "edge-crack-bending/constant/EdgeCrackBendingRange.hpp"
#include "free-surface-fracture/schema/FreeSurfaceFractureScreening.hpp"
#include "olivine-fracture/constant/OlivineOpeningToughness.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {
namespace {

constexpr double calibratedPercent = 100.0 * simulation::edgeCrackBending::maximumCalibratedCrackDepthFraction;

void publishCrackThreshold(Rml::ElementDocument& document, const char* identifier, const FreeSurfaceCrackThreshold& threshold) {
    char reading[64];
    if (threshold.depthMeters) {
        std::snprintf(reading, sizeof(reading), "%.2f mm · %.1f m", 1000.0 * *threshold.depthMeters, threshold.westOffsetMeters);
    } else if (threshold.hasTension) {
        std::snprintf(reading, sizeof(reading), "No crossing ≤%.0f%%", calibratedPercent);
    } else {
        setDocumentElementText(document, identifier, "No tension");
        return;
    }
    setDocumentElementText(document, identifier, reading);
}

} // namespace

void publishFreeSurfaceFractureScreening(Rml::ElementDocument& document, const FreeSurfaceFractureScreening& screening) {
    using namespace simulation::olivineFracture;
    constexpr double pascalsPerMegapascal = 1.0e6;
    setDocumentElementNumber(document, "free-surface-fracture-lower-toughness", "%.1f MPa·√m",
        lowerOpeningToughnessPascalRootMeters / pascalsPerMegapascal);
    setDocumentElementNumber(document, "free-surface-fracture-upper-toughness", "%.1f MPa·√m",
        upperOpeningToughnessPascalRootMeters / pascalsPerMegapascal);
    publishCrackThreshold(document, "free-surface-fracture-upper-face-lower-toughness", screening.upperFaceAtLowerToughness);
    publishCrackThreshold(document, "free-surface-fracture-lower-face-lower-toughness", screening.lowerFaceAtLowerToughness);
    publishCrackThreshold(document, "free-surface-fracture-upper-face-upper-toughness", screening.upperFaceAtUpperToughness);
    publishCrackThreshold(document, "free-surface-fracture-lower-face-upper-toughness", screening.lowerFaceAtUpperToughness);
    setDocumentElementNumber(document, "free-surface-fracture-limit", "Offsets from west · fit up to %.0f%% of skin", calibratedPercent);
}

} // namespace derivean::application::ui
