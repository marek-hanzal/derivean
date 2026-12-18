#include "SimulationTestSupport.hpp"
#include "crustal-surface/continent-cycle/ContinentCycleMultiSeedDiagnostic.hpp"
#include "crustal-surface/continent-cycle/ExperimentFiveOceanClosure.hpp"
#include "crustal-surface/continent-cycle/ExperimentFourRiftingAndSuture.hpp"
#include "crustal-surface/continent-cycle/ExperimentOneRigidTransport.hpp"
#include "crustal-surface/continent-cycle/ExperimentSixCollisionAndReRifting.hpp"
#include "crustal-surface/continent-cycle/ExperimentThreeCoreSurvival.hpp"
#include "crustal-surface/continent-cycle/ExperimentTwoBirthAndGrowth.hpp"

namespace derivean::simulation::test {

int runContinentCycleTests() {
    int failures = 0;
    continentCycle::runExperimentOneRigidTransportWithoutDeformation(failures);
    continentCycle::runExperimentTwoBirthAndGrowthDryVsHydrated(failures);
    continentCycle::runExperimentThreeCoreSurvivalKeelThermalCycle(failures);
    continentCycle::runExperimentFourRiftingAndSutureOrientation(failures);
    continentCycle::runExperimentFiveOceanicDriftAndClosure(failures);
    continentCycle::runExperimentSixCollisionSutureAndReRifting(failures);
    continentCycle::runMultiSeedDryVsHydratedFreeEvolutionDiagnostic(failures);
    return failures;
}

} // namespace derivean::simulation::test
