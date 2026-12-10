#include "SharedPostImpactSessionFixture.hpp"
#include "TestParallelExecutor.hpp"
#include "mixture-cooling/fn/BuildMixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/fn/EquilibrateCoolingShell.hpp"
#include "post-impact-convective-step/fn/ExchangePostImpactConvectiveFace.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "thermal-convection/fn/SuperadiabaticTemperatureDifference.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

bool verifyConvectiveFace() {
    using namespace postImpact;
    constexpr auto silicatePhase = phaseChange::dryPeridotitePhaseChange;
    const auto table = mixtureCooling::buildMixtureEnthalpyTable(coolingMaterials, enthalpyReferenceTemperatureKelvin);
    if (!table) {
        return false;
    }
    mixtureRadialCooling::MixtureCoolingShell geometry{};
    geometry.constituentsPerSquareMeter = {{{10.0, coolingMaterials[0]}, {0.0, coolingMaterials[1]}}};
    geometry.inwardAdiabaticTemperatureRiseRatio = 0.1;

    // The colder end starts solid. Check a small affine transfer and a stiff step crossing the solidus.
    constexpr std::array referenceEnthalpies{12e6, 32e6};
    const auto colder = mixtureRadialCooling::equilibrateCoolingShell(*table, geometry, referenceEnthalpies[0], 0);
    const auto hotter = mixtureRadialCooling::equilibrateCoolingShell(*table, geometry, referenceEnthalpies[1], 0);
    if (!colder || !hotter) {
        return false;
    }
    const double initialGap = thermalConvection::superadiabaticTemperatureDifferenceKelvin(
        colder->temperatureKelvin, hotter->temperatureKelvin, geometry.inwardAdiabaticTemperatureRiseRatio);
    bool valid = colder->temperatureKelvin < silicatePhase.solidusKelvin &&
                 hotter->temperatureKelvin > silicatePhase.liquidusKelvin;
    for (double durationSeconds : {0.01, 1000.0}) {
        mixtureRadialCooling::CompactMixtureCoolingShell outer{0.0, *colder, 2000.0};
        mixtureRadialCooling::CompactMixtureCoolingShell inner{0.0, *hotter, 0.0};
        if (!exchangePostImpactConvectiveFace(*table, geometry, geometry, outer, inner, referenceEnthalpies,
                                              durationSeconds)) {
            return false;
        }
        const double finalGap = thermalConvection::superadiabaticTemperatureDifferenceKelvin(
            outer.equilibrium.temperatureKelvin, inner.equilibrium.temperatureKelvin,
            geometry.inwardAdiabaticTemperatureRiseRatio);
        const double transferJoulesPerSquareMeter = outer.enthalpyChangeJoulesPerSquareMeter;
        valid &= finalGap > 0.0 && finalGap < initialGap && transferJoulesPerSquareMeter > 0.0 &&
                 transferJoulesPerSquareMeter == -inner.enthalpyChangeJoulesPerSquareMeter &&
                 std::abs(transferJoulesPerSquareMeter - 2000.0 * durationSeconds * finalGap) <
                     1e-10 * transferJoulesPerSquareMeter;
        valid &= (outer.equilibrium.temperatureKelvin > silicatePhase.solidusKelvin) == (durationSeconds == 1000.0);
    }
    mixtureRadialCooling::CompactMixtureCoolingShell outer{0.0, *hotter, 2000.0};
    mixtureRadialCooling::CompactMixtureCoolingShell inner{0.0, *colder, 0.0};
    return valid &&
           exchangePostImpactConvectiveFace(*table, geometry, geometry, outer, inner,
                                            {referenceEnthalpies[1], referenceEnthalpies[0]}, 1000.0) &&
           outer.enthalpyChangeJoulesPerSquareMeter == 0.0 && inner.enthalpyChangeJoulesPerSquareMeter == 0.0;
}

bool verifyDeepCoolingSplitConvectionAndReplay() {
    using namespace postImpact;
    constexpr double julianYearSeconds = 365.25 * 86400.0;
    constexpr double generationEndSeconds = 4.5e9 * julianYearSeconds;
    const auto& checkpoint = sharedDefaultSeedCheckpointAt1000Years();
    if (!checkpoint) {
        return false;
    }

    const auto executor = makeTestParallelExecutor();
    auto directSession = checkpoint->session;
    auto steppedSession = checkpoint->session;
    const auto direct = samplePostImpactPlanetCooling(directSession, generationEndSeconds, executor);
    if (!direct) {
        return false;
    }
    if (!samplePostImpactPlanetCooling(steppedSession, 128e6 * julianYearSeconds, executor) ||
        !samplePostImpactPlanetCooling(steppedSession, 256e6 * julianYearSeconds, executor)) {
        return false;
    }
    const auto stepped = samplePostImpactPlanetCooling(steppedSession, generationEndSeconds, executor);
    const double thermalResidual =
        (direct->storedEnergyLossJoules + direct->absorbedEnergyJoules - direct->radiatedEnergyJoules) /
        direct->radiatedEnergyJoules;
    const bool replayMatches = stepped && directSession.confirmed.allowSplitConvection &&
                               steppedSession.confirmed.allowSplitConvection &&
                               direct->surfaceTemperaturesKelvin == stepped->surfaceTemperaturesKelvin &&
                               direct->radiatedEnergyJoules == stepped->radiatedEnergyJoules &&
                               direct->storedEnergyLossJoules == stepped->storedEnergyLossJoules;
    const bool temperaturesValid = std::ranges::all_of(direct->surfaceTemperaturesKelvin, [](double temperatureKelvin) {
        return std::isfinite(temperatureKelvin) && temperatureKelvin > 0.0;
    });
    std::printf("[deep-cooling] 4.5 Ga split-convection=%d thermal residual %+.3e replay=%d\n",
                directSession.confirmed.allowSplitConvection, thermalResidual, replayMatches);
    return replayMatches && temperaturesValid && std::abs(thermalResidual) < 1.0e-10;
}

} // namespace

int runPostImpactConvectiveFaceTests() {
    if (!verifyConvectiveFace()) {
        std::puts("[convective-face] paired convection did not satisfy its balance or phase boundary");
        return 1;
    }
    if (!verifyDeepCoolingSplitConvectionAndReplay()) {
        std::puts("[deep-cooling] 4.5 Ga cooling failed split-convection recovery, balance, or replay");
        return 1;
    }
    return 0;
}

} // namespace derivean::simulation::test
