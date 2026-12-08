#include "AblationExperimentRunner.hpp"

#include <cstdio>
#include <utility>

namespace derivean::application::tool {

bool runBuiltInAblationExperimentSuite(
    const render::device::GraphicsDevice& graphicsDevice,
    std::uint64_t randomSeed,
    double targetCellSpacingKilometers,
    std::uint32_t lloydRelaxationIterations,
    double durationYears,
    const std::vector<PhysicsToggleOverride>& customToggleOverrides
) {
    struct ArmSpecification {
        std::string label;
        std::vector<PhysicsToggleOverride> overrides;
    };

    std::vector<ArmSpecification> experimentArms;
    if (!customToggleOverrides.empty()) {
        experimentArms.push_back(ArmSpecification{"BaselineAllPhysics", {}});
        experimentArms.push_back(ArmSpecification{"CustomAblatedConfiguration", customToggleOverrides});
    } else {
        experimentArms.push_back(ArmSpecification{"BaselineAllPhysics", {}});
        experimentArms.push_back(ArmSpecification{
            "AblateDifferentiationAndIsostasy",
            {PhysicsToggleOverride{"enableDifferentiationAndIsostasy", false}},
        });
        experimentArms.push_back(ArmSpecification{
            "AblateTwoLayerRayleighBenard",
            {PhysicsToggleOverride{"enableTwoLayerRayleighBenard", false}},
        });
        experimentArms.push_back(ArmSpecification{
            "AblateInteriorGeothermalHeat",
            {PhysicsToggleOverride{"enableInteriorGeothermalHeat", false}},
        });
        experimentArms.push_back(ArmSpecification{
            "AblateSolarInsolation",
            {PhysicsToggleOverride{"enableSolarInsolation", false}},
        });
    }

    std::printf(
        "=== DeRivean Headless A/B Ablation Lab (seed=%llu, requested=%.3f y, arms=%zu) ===\n",
        static_cast<unsigned long long>(randomSeed),
        durationYears,
        experimentArms.size()
    );

    std::vector<AblationExperimentSummary> summaries;
    summaries.reserve(experimentArms.size());
    bool allArmsHealthy = true;
    for (const ArmSpecification& arm : experimentArms) {
        AblationExperimentSummary summary{};
        if (!runSingleGeologicalExperimentArm(
                graphicsDevice,
                arm.label,
                randomSeed,
                targetCellSpacingKilometers,
                lloydRelaxationIterations,
                durationYears,
                arm.overrides,
                summary
            )) {
            std::fprintf(stderr, "[ablation] Failed to run experiment arm: %s\n", arm.label.c_str());
            return false;
        }
        printAblationExperimentSummary(summary);
        if (!verifyAblationSummaryDurationCompleted(summary)) {
            std::fprintf(
                stderr,
                "[ablation] FAILED duration completion gate on arm %s: elapsed=%.6f y, requested=%.6f y, remainder=%.6f y\n",
                arm.label.c_str(),
                summary.elapsedDurationYears,
                summary.requestedDurationYears,
                summary.unexecutedRemainderYears
            );
            allArmsHealthy = false;
        }
        if (!verifyAblationSummaryConservationHealthy(summary)) {
            std::fprintf(stderr, "[ablation] FAILED conservation gate on arm: %s\n", arm.label.c_str());
            allArmsHealthy = false;
        }
        summaries.push_back(std::move(summary));
    }

    if (summaries.size() >= 2U) {
        const AblationExperimentSummary& baseline = summaries.front();
        std::printf("\n=== A/B Delta Comparison vs %s ===\n", baseline.experimentLabel.c_str());
        for (std::size_t armIndex = 1U; armIndex < summaries.size(); ++armIndex) {
            const AblationExperimentSummary& candidate = summaries[armIndex];
            const double baselineRelief =
                baseline.surfaceElevationMeters.maximumValue - baseline.surfaceElevationMeters.minimumValue;
            const double candidateRelief =
                candidate.surfaceElevationMeters.maximumValue - candidate.surfaceElevationMeters.minimumValue;
            std::printf(
                "  %-34s dChemCrustMean=%+8.1f m | dLithMean=%+8.1f m | dRelief=%+8.1f m | dSurfT=%+7.2f K | dMantleT=%+7.2f K\n",
                candidate.experimentLabel.c_str(),
                candidate.chemicalCrustThicknessMeters.meanValue - baseline.chemicalCrustThicknessMeters.meanValue,
                candidate.lithosphereThicknessMeters.meanValue - baseline.lithosphereThicknessMeters.meanValue,
                candidateRelief - baselineRelief,
                candidate.surfaceTemperatureKelvin.meanValue - baseline.surfaceTemperatureKelvin.meanValue,
                candidate.upperMantleTemperatureKelvin.meanValue - baseline.upperMantleTemperatureKelvin.meanValue
            );
        }
    }

    return allArmsHealthy;
}

} // namespace derivean::application::tool
