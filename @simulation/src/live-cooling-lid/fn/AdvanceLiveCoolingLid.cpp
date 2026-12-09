#include "live-cooling-lid/fn/AdvanceLiveCoolingLid.hpp"

#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"
#include "thermal-fracture-release/fn/MeasureThermalCutSurfaceWork.hpp"
#include "thermoelastic-restraint/fn/EvaluateThermoelasticRestraint.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::liveCoolingLid {

std::optional<LiveCoolingLidState> advanceLiveCoolingLid(
    LiveCoolingLidState previous, std::span<const thermoelasticRestraint::ThermoelasticSection> sections,
    const LiveCoolingLidParameters& parameters, double ageSeconds) noexcept {
    using namespace parallelBrittleBonds;
    using namespace thermoelasticRestraint;
    if (!std::isfinite(ageSeconds) || ageSeconds < previous.bonds.ageSeconds) return std::nullopt;
    if (sections.empty()) {
        previous.connected = false;
        previous.thermalDriveWorkJoules -= previous.bonds.elasticEnergyJoules;
        previous.bonds.ageSeconds = ageSeconds;
        previous.bonds.imposedDisplacementMeters = 0.0;
        previous.bonds.supportForceNewtons = {};
        previous.bonds.elasticEnergyJoules = 0.0;
        previous.intactNeighborForceNewtons = 0.0;
        return previous;
    }
    const double ligamentFraction = 1.0 - parameters.initialFlawDepthFraction;
    if (sections.size() < 3 || !(ligamentFraction > 0.0 && ligamentFraction <= 1.0)) return std::nullopt;

    const auto strip = sections.subspan(1, sections.size() - 2);
    const std::size_t cutSection = previous.cutSection.value_or(parameters.cutSectionIndex);
    if (cutSection != parameters.cutSectionIndex || cutSection == 0 || cutSection >= sections.size() - 1) return std::nullopt;
    const auto selected = sections[cutSection];
    if (!previous.cutSection) previous.initialFlawDepthMeters = selected.thicknessMeters * parameters.initialFlawDepthFraction;
    previous.cutSection = cutSection;

    const std::array connectors{sections.front(), sections.back()};
    const double length = parameters.sectionLengthMeters;
    const double modulus = parameters.youngModulusPascals;
    const auto driver = evaluateThermoelasticRestraint(connectors, length, modulus);
    const auto intactStrip = evaluateThermoelasticRestraint(strip, length, modulus);
    const std::array intactSection{selected};
    const double remainingThickness = std::max(0.0, selected.thicknessMeters - previous.initialFlawDepthMeters);
    const std::array flawedSection{ThermoelasticSection{remainingThickness, selected.freeMeanStrain, selected.freePeakTensionPascals}};
    const auto intactLigament = evaluateThermoelasticRestraint(intactSection, length, modulus);
    if (!driver || !intactStrip || !intactLigament) return std::nullopt;

    const double halfWidth = parameters.totalWidthMeters / 2.0;
    constexpr std::array<std::size_t, 1> cut{0};
    const auto intactWork = thermalFractureRelease::measureThermalCutSurfaceWork(
        intactSection, cut, halfWidth, parameters.cleavageEnergyPerFaceJoulesPerSquareMeter);
    if (!intactWork) return std::nullopt;

    double weakStiffness = 0.0;
    double weakWork = 0.0;
    if (remainingThickness > 0.0) {
        const auto flawedLigament = evaluateThermoelasticRestraint(flawedSection, length, modulus);
        const auto surfaceWork = thermalFractureRelease::measureThermalCutSurfaceWork(
            flawedSection, cut, halfWidth, parameters.cleavageEnergyPerFaceJoulesPerSquareMeter);
        if (!flawedLigament || !surfaceWork) return std::nullopt;
        // Replace just the selected segment's compliance in the flawed strip.
        const double weakCompliance = intactStrip->complianceSquareMetersPerNewton +
            (flawedLigament->complianceSquareMetersPerNewton - intactLigament->complianceSquareMetersPerNewton);
        weakStiffness = halfWidth / weakCompliance;
        weakWork = *surfaceWork;
    }
    const double opening = -driver->freeExtensionMeters - intactStrip->freeExtensionMeters;
    const auto minimumForce = [&](double strengthPascals, double thicknessMeters) {
        return strengthPascals > 0.0 ? std::max(0.0, strengthPascals - selected.freePeakTensionPascals) *
            (halfWidth * thicknessMeters) : 0.0;
    };
    const ParallelBondLoading loading{
        parameters.totalWidthMeters / driver->complianceSquareMetersPerNewton,
        {weakStiffness, halfWidth / intactStrip->complianceSquareMetersPerNewton},
        {weakWork, *intactWork},
        {minimumForce(parameters.tensileStrengthPascals[0], flawedSection.front().thicknessMeters),
            minimumForce(parameters.tensileStrengthPascals[1], intactSection.front().thicknessMeters)},
    };
    if (!std::ranges::all_of(parameters.tensileStrengthPascals, [](double strength) {
            return std::isfinite(strength) && strength >= 0.0;
        }) || !std::isfinite(loading.minimumOpeningForceNewtons[0] + loading.minimumOpeningForceNewtons[1]) ||
        !std::isfinite(opening) ||
        !std::isfinite(loading.driverStiffnessNewtonsPerMeter + loading.supportStiffnessNewtonsPerMeter[0] +
            loading.supportStiffnessNewtonsPerMeter[1]) ||
        loading.driverStiffnessNewtonsPerMeter <= 0.0 || loading.supportStiffnessNewtonsPerMeter[0] < 0.0 ||
        loading.supportStiffnessNewtonsPerMeter[1] <= 0.0) return std::nullopt;

    // Evaluate failure at the new accepted thermal sample, holding its geometry and load fixed.
    // The change before fracture is drive work. Fracture then partitions the elastic release.
    const double displacement = std::max(0.0, opening);
    const auto loaded = sampleParallelBondLoading(previous.bonds, loading, displacement, ageSeconds);
    const auto fractured = evaluateParallelBondLoading(loaded, loading, displacement, ageSeconds);
    const auto held = sampleIntactParallelBondLoading(loading, displacement, ageSeconds);

    previous.connected = true;
    previous.thermalDriveWorkJoules += loaded.elasticEnergyJoules - previous.bonds.elasticEnergyJoules;
    previous.bonds = fractured;
    previous.intactNeighborForceNewtons = held.supportForceNewtons[1];
    if (!std::isfinite(previous.thermalDriveWorkJoules) ||
        !std::isfinite(previous.bonds.elasticEnergyJoules + previous.bonds.fractureWorkJoules +
            previous.bonds.releasedMechanicalEnergyJoules) ||
        !std::isfinite(held.elasticEnergyJoules)) return std::nullopt;
    return previous;
}

} // namespace derivean::simulation::liveCoolingLid
