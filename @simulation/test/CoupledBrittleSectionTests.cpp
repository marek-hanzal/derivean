#include "coupled-brittle-section/fn/EvaluateCoupledBrittleSection.hpp"
#include "post-impact-surface-patch/fn/EvaluatePostImpactPatch.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

[[nodiscard]] bool near(double measured, double expected) noexcept {
    return std::abs(measured - expected) < 1.0e-12;
}

[[nodiscard]] bool closesReleaseLedger(const coupledBrittleSection::CoupledBrittleReading& reading) noexcept {
    return near(reading.elasticEnergySpentJoules,
        reading.newSurfaceEnergyJoules + reading.releasedMechanicalEnergyJoules);
}

[[nodiscard]] bool verifiesCoupledElasticReleases() {
    using namespace coupledBrittleSection;
    constexpr CoupledBrittleSection coupled{1000.0, 1000.0, 0.07};
    constexpr CoupledBrittleSection independent{1000.0, 0.0, 0.07};
    // Both intact at 9 N. At 10 N the upper contact releases, and equilibrium moves
    // the upper bank by 6 mm and pre-stretch recovery adds 10 mm of opening. The lower link takes 2 N.
    const auto intact = advanceCoupledBrittleSection({}, coupled, {9.0, 0.0}, 1.0);
    const auto started = advanceCoupledBrittleSection(intact, coupled, {10.0, 0.0}, 2.0);
    const auto control = advanceCoupledBrittleSection({}, independent, {10.0, 0.0}, 2.0);
    const auto intactLower = advanceCoupledBrittleSection(control, independent, {10.0, 8.0}, 3.0);
    const auto extended = advanceCoupledBrittleSection(started, coupled, {10.0, 8.0}, 3.0);
    const auto closed = advanceCoupledBrittleSection(extended, coupled, {-20.0, 10.0}, 4.0);
    const auto reopened = sampleCoupledBrittleSection(closed, coupled, {10.0, 8.0});

    return !intact.contacts[0].fractureAgeSeconds && !intact.contacts[1].fractureAgeSeconds &&
        started.contacts[0].fractureAgeSeconds == 2.0 && !started.contacts[1].fractureAgeSeconds &&
        near(started.contacts[0].openingMeters, 0.016) && near(started.contacts[1].forceNewtons, 2.0) &&
        near(started.deeperForceChangeAtSurfaceFractureNewtons.value_or(0.0), 2.0) &&
        near(started.elasticEnergySpentJoules, 0.5 * 10.0 * started.contacts[0].openingMeters) && closesReleaseLedger(started) &&
        control.contacts[0].fractureAgeSeconds == 2.0 && !intactLower.contacts[1].fractureAgeSeconds &&
        extended.contacts[0].fractureAgeSeconds == 2.0 && extended.contacts[1].fractureAgeSeconds == 3.0 &&
        near(extended.elasticEnergySpentJoules - started.elasticEnergySpentJoules, 1.0 / 12.0) &&
        near(extended.newSurfaceEnergyJoules, 0.14) && closesReleaseLedger(extended) &&
        near(closed.contacts[0].openingMeters, 0.0) && near(closed.contacts[0].forceNewtons, -18.0) &&
        near(closed.contacts[1].openingMeters, 0.016) && near(closed.contacts[1].forceNewtons, 0.0) &&
        reopened.contacts[0].fractureAgeSeconds == 2.0 && reopened.contacts[1].fractureAgeSeconds == 3.0 &&
        near(reopened.contacts[0].openingMeters, 58.0 / 3000.0) &&
        reopened.elasticEnergySpentJoules == extended.elasticEnergySpentJoules &&
        reopened.newSurfaceEnergyJoules == extended.newSurfaceEnergyJoules;
}

[[nodiscard]] bool verifiesCompressionThroughBrokenContact() {
    using namespace coupledBrittleSection;
    constexpr CoupledBrittleSection section{1000.0, 1000.0, 0.07};
    CoupledBrittleReading upperBroken{};
    upperBroken.contacts[0].fractureAgeSeconds = 1.0;
    auto bothBroken = upperBroken;
    bothBroken.contacts[1].fractureAgeSeconds = 2.0;
    // The upper released bank displaces the lower bank by 2 mm. Both a slightly
    // and a strongly precompressed lower link must respond exactly as intact rock.
    for (double lowerForce : {-3.0, -6.0}) {
        const auto intact = sampleCoupledBrittleSection(upperBroken, section, {10.0, lowerForce});
        const auto closed = sampleCoupledBrittleSection(bothBroken, section, {10.0, lowerForce});
        if (!near(closed.contacts[1].forceNewtons, lowerForce + 2.0) ||
            !near(closed.contacts[1].forceNewtons, intact.contacts[1].forceNewtons) ||
            closed.contacts[1].openingMeters != 0.0 ||
            !near(closed.contacts[0].openingMeters, intact.contacts[0].openingMeters)) return false;
    }
    return true;
}

[[nodiscard]] bool verifiesPostImpactPropagation() {
    using namespace postImpact;
    constexpr LidBondGeometry geometry{0.125, 0.0625};
    constexpr double secondsPerDay = 86400.0;
    const auto atDay = [&](double day, std::uint32_t resolution = coolingSamplesPerDoubling) {
        return evaluatePostImpactPatch(day * secondsPerDay, MantleConvection::Disabled, resolution, geometry);
    };
    const auto before = atDay(6.18);
    const auto after = atDay(6.20);
    const auto tenDays = atDay(10.0);
    const auto oneHundredDays = atDay(100.0);
    const auto fine = atDay(100.0, 2U * coolingSamplesPerDoubling);
    if (!before || !after || !tenDays || !oneHundredDays || !fine || !before->centerLidFracture || !after->centerLidFracture ||
        !tenDays->centerLidFracture || !oneHundredDays->centerLidFracture || !fine->centerLidFracture) return false;
    const auto& shallow = *tenDays->centerLidFracture;
    const auto& deep = *oneHundredDays->centerLidFracture;
    const auto& refined = *fine->centerLidFracture;
    const double firstAge = deep.contacts[0].fractureAgeSeconds.value_or(0.0) / secondsPerDay;
    const double secondAge = deep.contacts[1].fractureAgeSeconds.value_or(0.0) / secondsPerDay;
    const double fineSecondAge = refined.contacts[1].fractureAgeSeconds.value_or(0.0) / secondsPerDay;
    const double transferredStress = shallow.deeperForceChangeAtSurfaceFractureNewtons.value_or(0.0) /
        (geometry.faceHeightMeters * geometry.centerSpacingMeters);
    const bool passed = !before->centerLidFracture->contacts[0].fractureAgeSeconds && firstAge > 6.18 && firstAge < 6.20 &&
        after->centerLidFracture->contacts[0].fractureAgeSeconds == shallow.contacts[0].fractureAgeSeconds &&
        shallow.contacts[0].fractureAgeSeconds == deep.contacts[0].fractureAgeSeconds &&
        !shallow.contacts[1].fractureAgeSeconds && shallow.contacts[1].forceNewtons < 0.0 && transferredStress > 0.0 &&
        secondAge > 20.0 && secondAge < 30.0 && std::abs(secondAge - fineSecondAge) < 0.05 * fineSecondAge &&
        deep.contacts[1].openingMeters > 0.0 && deep.contacts[1].openingMeters < geometry.centerSpacingMeters &&
        near(deep.newSurfaceEnergyJoules, 2.0 * shallow.newSurfaceEnergyJoules) && closesReleaseLedger(deep) &&
        std::abs(oneHundredDays->energyResidualJoulesPerSquareMeter) <
            1.0e-10 * oneHundredDays->columns[postImpactPatchCenterIndex].radiatedEnergyJoulesPerSquareMeter;
    std::printf("[crust-fracture] %s | surface %.4f d, deeper %.4f d (refined %.4f d), transfer %.3f MPa, surfaces %.3f mJ\n",
        passed ? "PASS" : "FAIL", firstAge, secondAge, fineSecondAge, transferredStress * 1.0e-6,
        1000.0 * deep.newSurfaceEnergyJoules);
    std::printf("[crust-fracture] openings at 100 d: %.3f / %.3f micrometers\n",
        1e6 * deep.contacts[0].openingMeters, 1e6 * deep.contacts[1].openingMeters);
    return passed;
}

} // namespace

int runCoupledBrittleSectionTests() {
    const bool elastic = verifiesCoupledElasticReleases() && verifiesCompressionThroughBrokenContact();
    const bool thermal = verifiesPostImpactPropagation();
    std::printf("[crust-fracture] force transfer, separation work, compression closure: %s\n", elastic ? "PASS" : "FAIL");
    return elastic && thermal ? 0 : 1;
}

} // namespace derivean::simulation::test
