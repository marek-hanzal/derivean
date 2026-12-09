#include "coupled-brittle-section/fn/EvaluateCoupledBrittleSection.hpp"

#include <algorithm>

namespace derivean::simulation::coupledBrittleSection {

namespace {

[[nodiscard]] std::array<double, 2> solveDisplacements(CoupledBrittleSection section,
    const std::array<bool, 2>& separated, const std::array<double, 2>& intactForces) noexcept {
    const double shear = section.shearStiffnessNewtonsPerMeter;
    const double axial = section.axialStiffnessNewtonsPerMeter;
    const double surfaceDiagonal = shear + (separated[0] ? axial : 2.0 * axial);
    const double deeperDiagonal = shear + (separated[1] ? axial : 2.0 * axial);
    const double surfaceLoad = separated[0] ? intactForces[0] : 0.0;
    const double deeperLoad = separated[1] ? intactForces[1] : 0.0;
    const double determinant = surfaceDiagonal * deeperDiagonal - shear * shear;
    double surface = (deeperDiagonal * surfaceLoad + shear * deeperLoad) / determinant;
    double deeper = (surfaceDiagonal * deeperLoad + shear * surfaceLoad) / determinant;

    // A separated face can close and carry compression, without recovering cohesion.
    if (separated[0] && surface < 0.0) {
        surface = 0.0;
        deeper = deeperLoad / deeperDiagonal;
    }
    if (separated[1] && deeper < 0.0) {
        deeper = 0.0;
        surface = surfaceLoad / surfaceDiagonal;
        if (separated[0]) surface = std::max(0.0, surface);
    }
    return {surface, deeper};
}

[[nodiscard]] double equilibrate(CoupledBrittleReading& reading, CoupledBrittleSection section,
    const std::array<double, 2>& intactForces) noexcept {
    const std::array separated{reading.contacts[0].fractureAgeSeconds.has_value(),
        reading.contacts[1].fractureAgeSeconds.has_value()};
    const auto displacement = solveDisplacements(section, separated, intactForces);
    const double axial = section.axialStiffnessNewtonsPerMeter;
    const double slip = displacement[0] - displacement[1];
    double elasticEnergy = 0.5 * section.shearStiffnessNewtonsPerMeter * slip * slip;
    for (std::size_t contact = 0; contact < reading.contacts.size(); ++contact) {
        const double pull = intactForces[contact] - axial * displacement[contact];
        elasticEnergy += 0.5 * pull * pull / axial;
        auto& response = reading.contacts[contact];
        if (separated[contact]) {
            response.openingMeters = displacement[contact];
            const double netPull = pull - section.shearStiffnessNewtonsPerMeter *
                (displacement[contact] - displacement[1 - contact]);
            response.forceNewtons = displacement[contact] > 0.0 ? 0.0 : std::min(0.0, netPull);
        } else {
            response.forceNewtons = intactForces[contact] + axial * displacement[contact];
            elasticEnergy += 0.5 * response.forceNewtons * response.forceNewtons / axial;
        }
    }
    return elasticEnergy;
}

} // namespace

CoupledBrittleReading advanceCoupledBrittleSection(CoupledBrittleReading reading, CoupledBrittleSection section,
    const std::array<double, 2>& intactForces, double ageSeconds) noexcept {
    double elasticEnergy = equilibrate(reading, section, intactForces);
    for (std::size_t event = 0; event < reading.contacts.size(); ++event) {
        auto accepted = reading;
        double greatestRelease = 0.0;
        double energyAfter = elasticEnergy;
        for (std::size_t contact = 0; contact < reading.contacts.size(); ++contact) {
            if (reading.contacts[contact].fractureAgeSeconds || reading.contacts[contact].forceNewtons <= 0.0) continue;
            auto candidate = reading;
            candidate.contacts[contact].fractureAgeSeconds = ageSeconds;
            const double remainingEnergy = equilibrate(candidate, section, intactForces);
            const double release = elasticEnergy - remainingEnergy;
            if (release < section.separationWorkJoules || release <= greatestRelease) continue;
            if (contact == 0 && !reading.contacts[1].fractureAgeSeconds) {
                candidate.deeperForceChangeAtSurfaceFractureNewtons = candidate.contacts[1].forceNewtons -
                    reading.contacts[1].forceNewtons;
            }
            greatestRelease = release;
            energyAfter = remainingEnergy;
            accepted = candidate;
        }
        if (greatestRelease == 0.0) break;
        accepted.elasticEnergySpentJoules += greatestRelease;
        accepted.newSurfaceEnergyJoules += section.separationWorkJoules;
        accepted.releasedMechanicalEnergyJoules += greatestRelease - section.separationWorkJoules;
        reading = accepted;
        elasticEnergy = energyAfter;
    }
    return reading;
}

CoupledBrittleReading sampleCoupledBrittleSection(CoupledBrittleReading history, CoupledBrittleSection section,
    const std::array<double, 2>& intactForces) noexcept {
    static_cast<void>(equilibrate(history, section, intactForces));
    return history;
}

} // namespace derivean::simulation::coupledBrittleSection
