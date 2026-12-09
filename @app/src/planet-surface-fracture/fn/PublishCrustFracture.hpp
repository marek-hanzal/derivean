#pragma once

#include "coupled-brittle-section/schema/CoupledBrittleReading.hpp"
#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-surface-bond/constant/SurfaceLidBondGeometry.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstddef>
#include <cstdio>

namespace derivean::application::ui {

inline void publishCrustFracture(Rml::ElementDocument& document,
    const std::optional<simulation::coupledBrittleSection::CoupledBrittleReading>& reading, bool fixtureEnabled) {
    if (!reading) {
        setDocumentElementText(document, "crust-fracture-depth", fixtureEnabled ? "—" : "Center conduction only");
        setDocumentElementText(document, "crust-fracture-ages", "—");
        setDocumentElementText(document, "crust-fracture-transfer", "—");
        setDocumentElementText(document, "crust-fracture-work", "—");
        return;
    }
    const auto& surfaceAge = reading->contacts[0].fractureAgeSeconds;
    const auto& deeperAge = reading->contacts[1].fractureAgeSeconds;
    const double layerHeightCentimeters = 100.0 * surfaceLidBondGeometry.faceHeightMeters;
    const double depthCentimeters = surfaceAge ? (deeperAge ? 2.0 : 1.0) * layerHeightCentimeters : 0.0;
    char depth[64];
    std::snprintf(depth, sizeof(depth), "%.2f / %.2f cm", depthCentimeters, 2.0 * layerHeightCentimeters);
    setDocumentElementText(document, "crust-fracture-depth", depth);
    const auto formatAge = [](char* text, std::size_t capacity, std::optional<double> age) {
        if (age) std::snprintf(text, capacity, "%.2f d", *age / orbit::secondsPerDay);
        else std::snprintf(text, capacity, "Intact");
    };
    char surface[24];
    char deeper[24];
    char ages[64];
    formatAge(surface, sizeof(surface), surfaceAge);
    formatAge(deeper, sizeof(deeper), deeperAge);
    std::snprintf(ages, sizeof(ages), "%s / %s", surface, deeper);
    setDocumentElementText(document, "crust-fracture-ages", ages);
    if (reading->deeperForceChangeAtSurfaceFractureNewtons) {
        constexpr double area = surfaceLidBondGeometry.centerSpacingMeters * surfaceLidBondGeometry.faceHeightMeters;
        setDocumentElementNumber(document, "crust-fracture-transfer", "%+.3f MPa",
            *reading->deeperForceChangeAtSurfaceFractureNewtons / area * 1.0e-6);
    } else {
        setDocumentElementText(document, "crust-fracture-transfer", "—");
    }
    setDocumentElementNumber(document, "crust-fracture-work", "%.3f mJ", 1000.0 * reading->newSurfaceEnergyJoules);
}

} // namespace derivean::application::ui
