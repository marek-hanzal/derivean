#include "SimulationTestSupport.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <format>

namespace derivean::simulation::test {
void checkForsteriteBoundaries(int& failures);

namespace {
using namespace thermodynamics;

struct ReferenceState {
    double pressurePascals;
    double temperatureKelvin;
    double solidVolume;
    double liquidVolume;
    double internalEnergy;
    double entropy;
    double liquidMassFraction;
};

// Independent quadrature, chemical-potential root and finite differences of Gibbs energy.
// The refinement comparison and units are in docs/forsterite.md.
constexpr std::array references{
    ReferenceState{0., 2400., 0., .0003868527312285, 1421995.81926, 647.67103318, 1.},
    ReferenceState{1.e8, 1900., .00033426264111954, 0., -367945.03844, -181.49946267, 0.},
    ReferenceState{1.e8, 2400., 0., .0003851443086961, 1415788.17722, 645.04879426, 1.},
    ReferenceState{24.e9, 2764., .000043766096481, .0002265925105636, 1757603.94476, 379.07335537, .83570577180648},
    ReferenceState{99.1e9, 4300., .000040980027948, .0001687888042220, 5615322.04560, 619.60760211, .80933346580415},
    ReferenceState{160.e9, 5200., .000184889228641, 0., 7740422.16137, 376.82660041, 0.},
};

void checkReference(int& failures, const ReferenceState& reference) {
    const auto purpose =
        reference.pressurePascals == 0. ? EvaluationPurpose::condensedReference : EvaluationPurpose::occupiedVolume;
    const auto reading = forsteriteLaw().evaluate(reference.pressurePascals, reference.temperatureKelvin, purpose);
    const auto inputs = std::format("Mg2SiO4 {} Pa {} K", reference.pressurePascals, reference.temperatureKelvin);
    requireSimulationCondition(failures, reading && !reading->upper, inputs.c_str());
    if (!reading) {
        return;
    }
    const auto& actual = reading->lower;
    requireSimulationNear(failures, (inputs + " solid volume").c_str(), actual.solidVolumeCubicMetersPerKilogram,
                          reference.solidVolume, 2.e-13, "m3/kg");
    requireSimulationNear(failures, (inputs + " liquid volume").c_str(), actual.liquidVolumeCubicMetersPerKilogram,
                          reference.liquidVolume, 2.e-13, "m3/kg");
    requireSimulationNear(failures, inputs.c_str(), actual.specificInternalEnergyJoulesPerKilogram,
                          reference.internalEnergy, .01, "J/kg");
    requireSimulationNear(failures, inputs.c_str(), actual.specificEntropyJoulesPerKilogramKelvin, reference.entropy,
                          2.e-6, "J/(kg K)");
    requireSimulationNear(failures, inputs.c_str(), actual.liquidMassFraction, reference.liquidMassFraction, 2.e-12,
                          "kg/kg");
}

void checkMeasurements(int& failures) {
    const auto law = forsteriteLaw();
    constexpr auto occupied = EvaluationPurpose::occupiedVolume;
    const auto cold = law.evaluate(11.155090949487878e9, 1327.9067216090302, occupied);
    const auto warm = law.evaluate(11.32907179702931e9, 1953.6097044164312, occupied);
    requireSimulationCondition(failures, warm && cold, "Katsura corrected olivine rows 34 and 48 are supported");
    if (warm && cold) {
        const double ratio =
            warm->lower.solidVolumeCubicMetersPerKilogram / cold->lower.solidVolumeCubicMetersPerKilogram;
        requireSimulationNear(failures, "Katsura corrected olivine rows 34/48", ratio,
                              .9635677494578355 / .9476363589200958, .0032, "m3/m3");
    }
    const auto liquid = law.evaluate(202650., 2400., occupied);
    requireSimulationCondition(failures, liquid && liquid->lower.liquidMassFraction == 1.,
                               "Shuseki 2 atm and 2400 K is liquid");
    if (liquid) {
        const double density = 2911. - .13 * (2400. - 273.15);
        requireSimulationNear(failures, "Shuseki 2 atm and 2400 K",
                              1. / liquid->lower.liquidVolumeCubicMetersPerKilogram, density, .03 * density, "kg/m3");
    }
    const auto partial = law.evaluate(24.e9, 2764., occupied);
    requireSimulationCondition(failures, partial && !partial->upper, "H3126 24 GPa 2764 K has a unique split");
    if (partial) {
        // A bulk balance on the measured liquid composition, with a separate five-point model allowance.
        const double expected = 1. - (3. - 1. / .43) * .0403044 / .1406931;
        requireSimulationNear(failures, "H3126 24 GPa 2764 K", partial->lower.liquidMassFraction, expected, .05,
                              "kg/kg");
    }
}

void checkConstantVolume(int& failures) {
    constexpr auto occupied = EvaluationPurpose::occupiedVolume;
    const auto heated = forsteriteLaw().evaluate(738047960., 2058.53680, occupied);
    requireSimulationCondition(failures, heated && heated->lower.liquidMassFraction == 0.,
                               "Solid isochore from 100 MPa, 1900 K");
    if (heated) {
        requireSimulationNear(failures, "738047960 Pa 2058.53680 K fixed volume",
                              heated->lower.solidVolumeCubicMetersPerKilogram, .00033426264111954, 2.e-13, "m3/kg");
        requireSimulationNear(failures, "738047960 Pa 2058.53680 K heating",
                              heated->lower.specificInternalEnergyJoulesPerKilogram + 367945.03844, 197500., .02,
                              "J/kg");
    }
}

} // namespace

int runForsteriteTests() {
    int failures = 0;
    for (const auto& reference : references) {
        checkReference(failures, reference);
    }
    checkConstantVolume(failures);
    checkMeasurements(failures);
    checkForsteriteBoundaries(failures);
    return failures;
}
} // namespace derivean::simulation::test
