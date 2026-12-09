#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-convective-step/fn/ExchangePostImpactConvectiveFace.hpp"
#include "mixture-cooling/fn/BuildMixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/fn/EquilibrateCoolingShell.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "thermal-convection/fn/SuperadiabaticTemperatureDifference.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

struct TrialBudget {
    std::stop_source cancellation;
    unsigned attempts = 0;
};

void advanceWithBudget(void* context, std::size_t count, ParallelExecutor::Task task, void* taskContext) {
    auto& budget = *static_cast<TrialBudget*>(context);
    // Bound the regression by work even if convergence falls back to minute steps.
    constexpr unsigned maximumTrials = 20'000;
    if (++budget.attempts >= maximumTrials) budget.cancellation.request_stop();
    for (std::size_t index = 0; index < count && !budget.cancellation.stop_requested(); ++index) task(taskContext, index, 0);
}

bool verifyConvectiveFace() {
    using namespace postImpact;
    constexpr auto silicatePhase = phaseChange::dryPeridotitePhaseChange;
    const auto table = mixtureCooling::buildMixtureEnthalpyTable(coolingMaterials, enthalpyReferenceTemperatureKelvin);
    if (!table) return false;
    mixtureRadialCooling::MixtureCoolingShell geometry{};
    geometry.constituentsPerSquareMeter = {{{10.0, coolingMaterials[0]}, {0.0, coolingMaterials[1]}}};
    geometry.inwardAdiabaticTemperatureRiseRatio = 0.1;

    // The colder end starts solid. Check a small affine transfer and a stiff step crossing the solidus.
    constexpr std::array referenceEnthalpies{12e6, 32e6};
    const auto colder = mixtureRadialCooling::equilibrateCoolingShell(*table, geometry, referenceEnthalpies[0], 0);
    const auto hotter = mixtureRadialCooling::equilibrateCoolingShell(*table, geometry, referenceEnthalpies[1], 0);
    if (!colder || !hotter) return false;
    const double initialGap = thermalConvection::superadiabaticTemperatureDifferenceKelvin(colder->temperatureKelvin,
        hotter->temperatureKelvin, geometry.inwardAdiabaticTemperatureRiseRatio);
    bool valid = colder->temperatureKelvin < silicatePhase.solidusKelvin && hotter->temperatureKelvin > silicatePhase.liquidusKelvin;
    for (double duration : {0.01, 1000.0}) {
        mixtureRadialCooling::CompactMixtureCoolingShell outer{0.0, *colder, 2000.0};
        mixtureRadialCooling::CompactMixtureCoolingShell inner{0.0, *hotter, 0.0};
        if (!exchangePostImpactConvectiveFace(*table, geometry, geometry, outer, inner, referenceEnthalpies, duration)) return false;
        const double finalGap = thermalConvection::superadiabaticTemperatureDifferenceKelvin(outer.equilibrium.temperatureKelvin,
            inner.equilibrium.temperatureKelvin, geometry.inwardAdiabaticTemperatureRiseRatio);
        const double transfer = outer.enthalpyChangeJoulesPerSquareMeter;
        valid &= finalGap > 0.0 && finalGap < initialGap && transfer > 0.0 && transfer == -inner.enthalpyChangeJoulesPerSquareMeter &&
            std::abs(transfer - 2000.0 * duration * finalGap) < 1e-10 * transfer;
        valid &= (outer.equilibrium.temperatureKelvin > silicatePhase.solidusKelvin) == (duration == 1000.0);
    }
    mixtureRadialCooling::CompactMixtureCoolingShell outer{0.0, *hotter, 2000.0};
    mixtureRadialCooling::CompactMixtureCoolingShell inner{0.0, *colder, 0.0};
    return valid && exchangePostImpactConvectiveFace(*table, geometry, geometry, outer, inner,
        {referenceEnthalpies[1], referenceEnthalpies[0]}, 1000.0) &&
        outer.enthalpyChangeJoulesPerSquareMeter == 0.0 && inner.enthalpyChangeJoulesPerSquareMeter == 0.0;
}

} // namespace

int runPostImpactConvectiveFaceTests() {
    if (!verifyConvectiveFace()) {
        std::puts("[deep cooling] paired convection did not satisfy its balance or phase boundary");
        return 1;
    }
    return 0;
}

int runPostImpactDeepCoolingTests() {
    using namespace postImpact;
    constexpr double yearSeconds = 365.25 * 86400.0;
    constexpr double targetAgeSeconds = 4.5e9 * yearSeconds;
    auto directSession = buildPostImpactPlanetSession();
    auto steppedSession = buildPostImpactPlanetSession();
    if (!directSession || !steppedSession) return 1;

    TrialBudget directBudget;
    TrialBudget steppedBudget;
    const ParallelExecutor directExecutor{&directBudget, 1, advanceWithBudget};
    const ParallelExecutor steppedExecutor{&steppedBudget, 1, advanceWithBudget};
    const auto direct = samplePostImpactPlanetCooling(*directSession, targetAgeSeconds, directExecutor, directBudget.cancellation.get_token());
    if (!direct) {
        std::printf("[deep cooling] target rejected at %.9g years after %u regional trials\n",
            directSession->cursor.ageSeconds / yearSeconds, directBudget.attempts);
        return 1;
    }
    const auto sample = [&](double ageSeconds) {
        return samplePostImpactPlanetCooling(*steppedSession, ageSeconds, steppedExecutor, steppedBudget.cancellation.get_token());
    };
    if (!sample(128e6 * yearSeconds) || !sample(256e6 * yearSeconds)) return 1;
    const auto stepped = sample(targetAgeSeconds);
    const double residual = (direct->storedEnergyLossJoules + direct->absorbedEnergyJoules - direct->radiatedEnergyJoules) /
        direct->radiatedEnergyJoules;
    const bool replay = stepped && directSession->confirmed.allowSplitConvection && steppedSession->confirmed.allowSplitConvection &&
        direct->surfaceTemperaturesKelvin == stepped->surfaceTemperaturesKelvin &&
        direct->radiatedEnergyJoules == stepped->radiatedEnergyJoules &&
        direct->storedEnergyLossJoules == stepped->storedEnergyLossJoules;
    const bool validTemperature = std::ranges::all_of(direct->surfaceTemperaturesKelvin,
        [](double kelvin) { return std::isfinite(kelvin) && kelvin > 0.0; });
    std::printf("[deep cooling] 4.5 Ga requested, direct/stepped trials %u/%u, thermal residual %+.3e, replay %d\n",
        directBudget.attempts, steppedBudget.attempts, residual, replay);
    return replay && validTemperature && std::abs(residual) < 1e-10 ? 0 : 1;
}

} // namespace derivean::simulation::test
