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
    const auto publishEnergy = [&](const char* identifier, double firstJoules, double secondJoules) {
        if (bond.contact) {
            char energies[64];
            std::snprintf(energies, sizeof(energies), "%.3f / %.3f mJ", 1000.0 * firstJoules, 1000.0 * secondJoules);
            setDocumentElementText(document, identifier, energies);
        } else {
            setDocumentElementText(document, identifier, "—");
        }
    };
    const auto contact = bond.contact.value_or(simulation::brittleBond::BrittleBondResponse{});
    publishEnergy("center-bond-elastic-energy", contact.initialElasticEnergyJoules, contact.remainingElasticEnergyJoules);
    publishEnergy("center-bond-fracture-energy", contact.newSurfaceEnergyJoules, contact.releasedMechanicalEnergyJoules);
}

} // namespace derivean::application::ui
