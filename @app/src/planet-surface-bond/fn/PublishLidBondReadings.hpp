#pragma once

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-surface-bond/constant/SurfaceLidBondGeometry.hpp"
#include "post-impact-lid-bond/schema/LidBondReading.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {

inline void publishLidBondReadings(Rml::ElementDocument& document, const simulation::postImpact::LidBondReading& bond) {
    if (bond.fractureAgeSeconds) {
        setDocumentElementNumber(document, "center-bond-state", "Broken at %.3f d", *bond.fractureAgeSeconds / orbit::secondsPerDay);
    } else {
        setDocumentElementText(document, "center-bond-state", bond.contact ? "Intact" : "Waiting for solid layer");
    }
    if (bond.openingMeters) {
        char opening[64];
        std::snprintf(opening, sizeof(opening), "%.3f mm / %.0f mm cell",
            1000.0 * *bond.openingMeters, 1000.0 * surfaceLidBondGeometry.centerSpacingMeters);
        setDocumentElementText(document, "center-bond-opening", opening);
    } else {
        setDocumentElementText(document, "center-bond-opening", "—");
    }
    const auto publishEnergy = [&](const char* identifier, double millijoules) {
        if (bond.contact) {
            setDocumentElementNumber(document, identifier, "%.3f mJ", millijoules);
        } else {
            setDocumentElementText(document, identifier, "—");
        }
    };
    const auto contact = bond.contact.value_or(simulation::brittleBond::BrittleBondResponse{});
    publishEnergy("center-bond-before", 1000.0 * contact.initialElasticEnergyJoules);
    publishEnergy("center-bond-after", 1000.0 * contact.remainingElasticEnergyJoules);
    publishEnergy("center-bond-surface", 1000.0 * contact.newSurfaceEnergyJoules);
    publishEnergy("center-bond-release", 1000.0 * contact.releasedMechanicalEnergyJoules);
}

} // namespace derivean::application::ui
