#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"

#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

int runPostImpactInitialStateTests() {
    using namespace postImpact;
    constexpr double mantleDepth = surfaceRadiusMeters - coreRadiusMeters;
    const auto surface = samplePostImpactState(0.0);
    const auto middleMantle = samplePostImpactState(0.5 * mantleDepth);
    const auto boundary = samplePostImpactState(mantleDepth);
    const auto belowBoundary = samplePostImpactState(mantleDepth + 1.0);
    const auto center = samplePostImpactState(surfaceRadiusMeters);
    if (!surface || !middleMantle || !boundary || !belowBoundary || !center) {
        std::fprintf(stderr, "Post-impact initial state: could not sample the entire body.\n");
        return 1;
    }

    const double massFromVolumes = coreDensityKilogramsPerCubicMeter * coreVolumeCubicMeters +
                                   mantleDensityKilogramsPerCubicMeter * mantleVolumeCubicMeters;
    const bool inventory =
        std::abs(massFromVolumes / totalMassKilograms - 1.0) < 1e-14 &&
        std::abs(coreDensityKilogramsPerCubicMeter * coreVolumeCubicMeters / totalMassKilograms - coreMassFraction) <
            1e-14 &&
        boundary->metallicIronMassFraction == 0.0 && belowBoundary->metallicIronMassFraction == 1.0 &&
        center->densityKilogramsPerCubicMeter > boundary->densityKilogramsPerCubicMeter;
    const bool hydrostatic = surface->pressurePascals == 0.0 &&
                             std::abs(middleMantle->pressurePascals / 1e9 - 60.9261) < 0.001 &&
                             std::abs(boundary->pressurePascals / 1e9 - 123.4325) < 0.001 &&
                             std::abs(center->pressurePascals / 1e9 - 328.0796) < 0.001 &&
                             belowBoundary->pressurePascals > boundary->pressurePascals &&
                             belowBoundary->pressurePascals - boundary->pressurePascals < 150000.0;
    const bool thermal =
        surface->temperatureKelvin == mantlePotentialTemperatureKelvin &&
        std::abs(middleMantle->temperatureKelvin - 5385.82) < 0.1 &&
        std::abs(boundary->temperatureKelvin - 6543.42) < 0.1 && std::abs(center->temperatureKelvin - 8794.06) < 0.1 &&
        belowBoundary->temperatureKelvin > boundary->temperatureKelvin &&
        belowBoundary->temperatureKelvin - boundary->temperatureKelvin < 0.01 && surface->liquidVolumeFraction == 1.0 &&
        boundary->liquidVolumeFraction == 1.0 && center->liquidVolumeFraction == 1.0;
    const bool bounds = !samplePostImpactState(-1.0) && !samplePostImpactState(surfaceRadiusMeters + 1.0) &&
                        !samplePostImpactState(std::numeric_limits<double>::quiet_NaN());
    std::printf(
        "[post-impact] Mass and composition %s, hydrostatic profile %s, thermal profile %s, sample bounds %s.\n",
        inventory ? "PASS" : "FAIL", hydrostatic ? "PASS" : "FAIL", thermal ? "PASS" : "FAIL",
        bounds ? "PASS" : "FAIL");
    return inventory && hydrostatic && thermal && bounds ? 0 : 1;
}

} // namespace derivean::simulation::test
